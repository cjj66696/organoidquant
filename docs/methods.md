# Measurement definitions

## Axes and calibration

Pass image data as CZYX, individual channels and masks as ZYX. Spacing is required in (z, y, x) micrometres for physical measurements. Check the acquisition metadata yourself. Reading a TIFF does not set the calibration. A non-singleton time, RGB or unknown axis requires explicit selection or remapping. No filename conventions are assumed.

## Geometry

The volume of an object is its voxel count times the product of the three spacings. Positive label IDs are grouped across the entire field. A label touching an acquisition edge is flagged and retained. Coordinates are calibrated before moment calculations.

For cell axes use the centroid covariance of the occupied voxel centres plus the within-voxel covariance diag(spacing²)/12. If λ is an eigenvalue, its equivalent solid ellipsoid has full axis length 2√(5λ). The three lengths are sorted from longest to shortest. The four ratios are long/short, middle/short, long/middle and short/√(long × middle). These lengths measure the supplied label and depend on how the label was generated.

Whole-tissue measurements include all foreground voxels. Z thickness is the inclusive span between first and last occupied slices. XY projection axes use 4√λ of calibrated projected pixel centres. An XY hole is an enclosed gap in the projection. The volume of an internal cavity cannot be inferred from that area. Empty masks yield zero geometric measures with the same keys.

## Signal processing

Preprocessing subtracts a Gaussian background, rescales by percentiles, optionally corrects a depth-dependent intensity trend and smooths in voxel units. Constant signals normalize to zero. Check raw and processed signals together. For quantitative comparisons use a consistent acquisition and processing protocol.

The optional tissue baseline takes the maximum of individually normalized channels, smooths it, and thresholds the positive values by percentile. It can fill slice holes or retain the largest 26-connected component. Sparse or saturated signals may make percentile normalization uninformative. Inspect the mask or supply a reviewed mask directly.

## Depth and overlap

Depth is the Euclidean distance to the nearest background voxel centre, including holes and a one-voxel exterior background pad. Divide by the maximum interior distance over the entire mask. Bins are left-closed, with the maximum included in the final bin. Label 0 marks background. Small objects may leave some bins empty. Distances in disconnected objects share one scale.

Profiles use raw intensities unless normalized explicitly. Empty bins have zero volume and undefined mean and percentile. Pairwise Pearson correlations use all masked voxels. Jaccard uses a strict greater-than threshold per channel. A constant channel has undefined correlation and an empty union has undefined Jaccard.

## Skeleton length

The foreground voxels of a supplied centreline form a 26-neighbour graph. Each undirected edge contributes the Euclidean distance between calibrated voxel centres exactly once. An isolated site contributes zero. Thick skeletons, short diagonal connections and junctions can add edges. This measure is sensitive to skeletonization and may differ from traced branch lengths. No silent fallback between graph definitions occurs. The vessel mask uses the same connectivity for components.

## Verification scope

Synthetic tests cover cuboids, singleton labels, sparse IDs, permutations, empty inputs, TIFF axes, projections, signal statistics, directed neighbour offsets and random graphs. The reference graph implementation enumerates pairs of points independently. Numerical checks alone cannot establish accuracy for a new acquisition or segmentation pipeline.

## Optional nuclear segmentation

The classic Cellpose 3 adapter accepts a finite ZYX intensity volume with square XY pixels. The default uses the local nuclei cache. Loading with explicit download permission delegates weight acquisition to the backend. No model weights are shipped. Reuse the model object between calls. The package never trains a network.

The 3D path passes anisotropy Z/X to the backend. Diameter is expressed in XY pixels. A single plane uses 2D inference. With mode "slices", each plane gets independent IDs and no stitching. The minimum size counts voxels per returned object or pixels per plane in slice mode. An object ID is compacted once after filtering. Review the backend parameters and segmentation against the original channel before interpreting a measurement. The supplied smoke test uses two synthetic objects and checks distinct IDs, background and mid-plane continuity.

## Bright tube reconstruction and surface export

Use a single registered channel with bright tubular structures. Preprocessing is optional and separate. Frangi filtering operates on an isotropic working grid using linear interpolation, an origin at the first voxel centre and nearest padding. The default grid step is the smallest input spacing. The working grid has a configurable voxel limit. Choose a coarser grid or crop large fields with care. Sigma values in micrometres are filter scales, not measured vessel radii.

The response is interpolated back to the input grid. Seeds at or above the upper percentile of positive response grow through voxels at or above the lower percentile with 26-connectivity. Components below min_voxels are dropped. The default percentiles (95, 99) illustrate a selective threshold. Inspect the response and mask before using the skeleton. Sampling and thinning can affect graph topology. A nonempty mask can yield no skeleton. Constant images return empty masks.

Marching cubes uses level 0.5 over a binary mask padded by one background voxel. This closes surfaces at cropped boundaries, including objects reaching the image edge. The padding offset is removed. Return values are XYZ vertices in micrometres and outward zero-based triangles. OBJ uses one-based faces. Surface coordinates can extend half a voxel beyond the outermost centres. Volumes come from mask voxel counts.

## Spatial statistics

Analyze one registered field at a time. Each positive ID contributes its centroid in physical ZYX coordinates, even if its voxels are disconnected. Tissue depth and distance to a supplied vessel mask sample Euclidean distance maps at the nearest rounded centroid voxel (ties to even). Centroids outside tissue have undefined depth. Empty vessels and absent neighbour groups yield NaN. Nearest-neighbour distances use continuous centroids, exclude the same row and allow other coincident points. Per-group distances and grid entropy require one externally supplied group label per point in row order. Local Shannon entropy uses log base two in occupied half-open cubes anchored at zero. No biological stage is inferred.

For n points and observation volume V, count ordered pairs of distinct rows within distance r, including the upper bound. Multiply the count by V / (n × (n − 1)). L = (3K / (4π))^(1/3). Fewer than two points yield undefined curves.

- With volume_um3, no edge correction is applied. Boundary truncation can bias K downward.
- With box_um, coordinates must lie in a zero-based rectangular observation window. Each pair is weighted by the reciprocal overlap fraction of the box and its translation by the pair displacement. This fraction is the product over axes of (1 − absolute displacement / side length). Radii must be smaller than the shortest side. Large radii can produce unstable weights. Use the actual observation window, never just the extrema of detected points.

Interpret K and L as descriptive summaries. No significance, confidence envelope or validation against experimental ground truth is implied.
