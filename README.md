# OrganoidQuant

**Calibrated 3D microscopy measurements in Python** · 类器官三维显微图像定量分析

Measure the volume and shape of labeled cells, inspect depth profiles in a tissue mask, and quantify an existing skeleton. Run on a CPU with NumPy arrays or TIFF stacks, without model downloads.

[Quickstart notebook](examples/quickstart.ipynb) · [Definitions and limits](docs/methods.md) · [Agent skill](skills/organoid-analysis/SKILL.md) · [Synthetic tests](tests/)

## Try a calibrated measurement

Use Python 3.11+ in a virtual environment. From a clone of this repository run

```sh
python -m pip install .
python examples/synthetic.py
```

For installation directly from GitHub with Git available, run

```sh
python -m pip install "organoidquant @ git+https://github.com/cjj66696/organoidquant.git@v0.1.0"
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

## Command line

```sh
organoidquant labels.tif cells.csv --axes ZYX --spacing 2.0 1.0 1.0
```

Replace the example spacing with the physical sampling of your stack. Supply a **single-channel integer label image** with background 0. The command writes a new CSV and refuses to replace an existing file. The Python API accepts arrays directly. Learned cell segmentation and biological identity assignment are outside this release.

## 中文使用要点

- 多通道图像使用 `CZYX`，单通道图像、掩膜和标签使用 `ZYX`。所有物理尺寸按 Z、Y、X 顺序输入，单位 µm。
- 为每个对象提供一个正整数 ID。相同 ID 的不连通区域会作为同一个对象计量。边界标记可用于检查采集范围截断。
- 分析真实图像前，核实通道含义、体素标定和分割质量。空分区的信号及无法定义的相关系数以 NaN 表示。
- 示例完全由程序生成。合成测试验证数值与软件行为，实际样本仍需独立核查。

## Verify the installation

```sh
python -m unittest discover -s tests -v
python examples/synthetic.py
```

Research software. Measurements describe the supplied arrays and masks. No clinical or diagnostic claims are made.
