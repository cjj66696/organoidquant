---
name: organoid-analysis
description: Measure calibrated labeled cells, tissue masks, channel profiles and skeletons in 3D microscopy, including Cellpose 3, vessel reconstruction and spatial point statistics with OrganoidQuant. Use for array or TIFF measurement requests and synthetic reproducibility checks.
---

# Calibrated microscopy measurements

1. Confirm the desired measurement, source axes, channel roles and ZYX voxel spacing in micrometres. Ask for missing calibration before reporting physical quantities. Keep images local.
2. Use an isolated Python environment with OrganoidQuant installed. Test the pipeline with the synthetic example first. Confirm the input is a reviewed label array, binary mask or intensity stack as required.
3. For a single-channel label TIFF, use `organoidquant INPUT NEW.csv --axes ZYX --spacing Z Y X` with confirmed axes and numeric spacings. Choose a new output path. For arrays use `cell_geometry`, `tissue_metrics`, `radial_profile`, `colocalization` or `vessel_metrics` as appropriate.
4. For nuclear segmentation confirm a single ZYX channel, square XY pixels, plane versus volume mode and a trusted model. Load cached weights, with downloads only when requested. Preserve the distinction between nuclear and whole-cell labels.
5. For bright vessels choose physical scales, review the reconstructed mask and skeleton, and export a new OBJ only when requested. For spatial features confirm co-registration. Use one sample per analysis, document group labels and choose a rectangular window for translation correction or an uncorrected ROI volume.
6. Review boundary flags, empty bins, segmentation provenance and the mask overlay. Report graph length as a 26-neighbour edge sum. Record software version, axes, spacing, units and exclusions.
7. Keep source images and identifiers out of public results. Never infer biological identity, experimental validity or diagnosis from geometry alone.
