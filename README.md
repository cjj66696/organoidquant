# OrganoidQuant

**Calibrated 3D microscopy measurements in Python** · 类器官三维显微图像定量分析

Measure cells and tissue, reconstruct vessel surfaces from intensity stacks and analyze 3D point patterns. The core runs on CPU without model downloads. An optional Cellpose 3 adapter segments nuclei.

[Quickstart notebook](examples/quickstart.ipynb) · [Definitions and limits](docs/methods.md) · [Agent skill](skills/organoid-analysis/SKILL.md) · [Synthetic tests](tests/)

## Try a calibrated measurement

Use Python 3.11+ in a virtual environment. From a clone of this repository run

```sh
python -m pip install .
python examples/synthetic.py
```

For installation directly from GitHub with Git available, run

```sh
python -m pip install "organoidquant @ git+https://github.com/cjj66696/organoidquant.git@v0.2.0"
```

```python
import numpy as np
import organoidquant as oq

# An 8 × 8 × 4 voxel label, sampled twice as far apart in Z.
labels = np.zeros((12, 20, 20), dtype=np.uint16)
labels[4:8, 6:14, 6:14] = 1
spacing = (2.0, 1.0, 1.0)  # Z, Y, X in µm
cells = oq.cell_geometry(labels, spacing)
assert cells.volume_um3.iloc[0] == 512.0
print(cells[["cell_id", "volume_um3", "axis_long_um", "touch_z"]])
```

A rectangular block with equal physical sides has equal moment-based axes even when its pixel counts differ. Axes refer to an equivalent ellipsoid. See the [formula and assumptions](docs/methods.md).

## What you can measure

| API | Input | Result |
| --- | --- | --- |
| `read_stack`, `standardize_to_czyx` | TIFF, OME-TIFF or array | Channels first, then depth, height and width |
| `preprocess_channel`, `tissue_mask` | One channel or a full stack | Corrected intensities or a baseline tissue mask |
| `cell_geometry` | Nonnegative integer labels | Volume, three axes, four ratios and boundary flags per ID |
| `tissue_metrics` | Binary tissue mask | Volume, projection area, XY axes, holes and thickness |
| `radial_profile` | Image and tissue mask | Voxel counts, volume, mean and 90th percentile per channel and depth bin |
| `colocalization` | Image, ROI and thresholds | Pearson correlation and thresholded Jaccard overlap |
| `skeleton_length_um`, `vessel_metrics` | Supplied binary skeleton and optional vessel mask | Weighted graph length, component count and volume |
| `segment_nuclei` | One ZYX channel, optional Cellpose 3 backend | 3D or independent plane labels |
| `reconstruct_vessels` | Bright tubular signal and physical scales | Response, binary mask, skeleton and measurements |
| `surface_mesh`, `write_obj` | Binary mask and spacing | Calibrated triangles or a new OBJ file |
| `spatial_features`, `nearest_by_type` | Label image or physical points | Centroids, nearest neighbours, tissue depth and vessel distances |
| `grid_entropy`, `ripley_k_3d` | Physical points and a defined analysis window | Local mixing and 3D K/L curves |

## New in 0.2 · 血管重建与空间统计

Run [the complete synthetic example](examples/volumes.py) with `python examples/volumes.py`. For your own registered stacks, choose the channel, scales, thresholds and spacing explicitly.

```python
import numpy as np
import organoidquant as oq

# vessel_channel and labels share one ZYX grid
net = oq.reconstruct_vessels(vessel_channel, spacing, sigmas_um=[1, 2])
oq.write_obj("surface.obj", net["mask"], spacing)
table = oq.spatial_features(labels, spacing, vessels=net["mask"])
points = table[["z_um", "y_um", "x_um"]].to_numpy()
curve = oq.ripley_k_3d(points, [5, 10, 15], box_um=np.array(labels.shape) * spacing)
```

Use a box only for a rectangular observation window, with radii below its shortest side. For an irregular ROI supply `volume_um3` and report the result as uncorrected. See [interpretation and units](docs/methods.md).

## Optional Cellpose 3 · 可选核分割

Use a separate Python 3.12 environment for the classic nuclei model. From the repository root run

```sh
python -m pip install ".[cellpose]"
```

```python
import organoidquant as oq

# Reads cached nuclei weights. To permit a first download pass allow_download=True.
model = oq.load_cellpose()
nuclei = oq.segment_nuclei(nuclear_channel, spacing, model=model, mode="3d")
```

Pass `weights=` only for trusted local Cellpose 3 files. Weights are excluded from the package. The adapter targets Cellpose 3.1.1.3 and assumes square XY pixels. It returns nuclear labels. Whole-cell shape requires appropriate cell labels.

## Command line

```sh
organoidquant labels.tif cells.csv --axes ZYX --spacing 2.0 1.0 1.0
```

Replace the example spacing with the physical sampling of your stack. Supply a **single-channel integer label image** with background 0. The command writes a new CSV and refuses to replace an existing file. The Python API accepts arrays directly. Segmentation, surface extraction and spatial analysis are available through Python. Group labels are supplied by the caller.

## 中文使用要点

- 多通道图像使用 `CZYX`，单通道图像、掩膜和标签使用 `ZYX`。所有物理尺寸按 Z、Y、X 顺序输入，单位 µm。
- 为每个对象提供一个正整数 ID。相同 ID 的不连通区域会作为同一个对象计量。边界标记可用于检查采集范围截断。
- 分析真实图像前，核实通道含义、体素标定和分割质量。空分区的信号及无法定义的相关系数以 NaN 表示。
- 三维模式将核视作跨层对象，逐层模式给每一层独立编号。血管模型按物理尺度增强亮管状信号，导出的 OBJ 顶点采用 XYZ 顺序。
- 空间统计使用实际长度单位。仅对长方体观测窗提供平移边界校正，任意形状区域的 K 函数结果保留未校正标记。
- 示例完全由程序生成。合成测试验证数值与软件行为，实际样本仍需独立核查。

## Verify the installation

```sh
python -m unittest discover -s tests -v
python examples/synthetic.py
```

With the optional adapter and cached nuclei weights, run `python tests/cellpose_smoke.py` for the separate CPU integration check. The standard tests use a deterministic substitute for the backend.

Research software. Measurements describe the supplied arrays and masks. No clinical or diagnostic claims are made.
