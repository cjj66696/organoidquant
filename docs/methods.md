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
