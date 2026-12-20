# Do the two unnumbered PHerc. 1447 proposals meet other public surfaces?

This is the plan for an external geometry check of the [two existing single-sheet candidates](checks.md). It fixes the comparisons **after** counting eligible intersections and **before** computing agreement with the candidate and control meshes. These are exploratory data. Previous Scroll Layers work used ATLAS for other tasks. A public ATLAS patch can share upstream information with M7, contain an error, or trace a different sheet. Agreement cannot establish winding identity or new coverage.

## Frozen predictions

Use the [released implementation](https://github.com/andreaenea0/scroll-layers/tree/03138e04e9af89b6053e4271b545efa5a8a0415f/recto/stack) on PHerc. 1447, native scan `20250521151220` at 8.64 µm. For each of w058–w060 and w060–w062, the main method is the [one-sheet review surface](README.md) using the two supplied flanks and M7. The main comparator is local M7 with the same flanks. Additional controls are the midpoint, the stricter supported subset, and a single native VC3D neighbor step from each side. The native controls have only one flank. No ATLAS meshes enter the prediction.

## Independent selection of test rays

Use all 1,282 patches of [ATLAS-15k](https://huggingface.co/datasets/Qualzz20/ATLAS-15k/tree/fabd0c5496d5584a5f4c5783ee60d471198e182f) in the same scan with `3DINK_PRIZE_ALLOWED` true. Check shards 15–17 using the published [pins](../../bench/sources.py). This uses a consistent data subset for geometry. There is no ink inference.

1. Reconstruct the native input rays from the two public flanks using the original bracket routine. A ray is active if it passes the original geometric checks and its length is strictly between 4 and 80 voxels. Neither a candidate nor an M7 mask determines eligibility.
2. Intersect each ray with all eligible ATLAS triangles. Use the same main diagonal as in the other Scroll Layers tests. Require all four vertices of a quad to have positive coordinates and all four edge lengths below six voxels. Keep intersections at least six voxels from each end along the ray with absolute triangle-normal cosine at least 0.60.
3. Drop rays with no such intersection or with a spread above three voxels across all such depths. Take the midrange of the smallest and largest surviving depths as the reference. Each ray counts once even if multiple patches overlap. Do not select the depth closest to any method.
4. The resulting counts are 3,630 out of 69,548 active rays and 3,190 out of 73,057. The spread test excludes 24 and 182 conflicting rays. Both intervals have 18 contributing patches. The largest four-neighbor components contain 540 and 646 grid positions. This is a limited, spatially correlated subset of each winding.

## Scoring

The main measure for each interval is the fraction of these rays where the candidate intersects the segment within **two native voxels** of the ATLAS reference, measured along the ray. Count no prediction as a miss. For multiple intersections of a prediction, use the existing [midpoint selection](../winding/crossing.cpp). Report both intervals, their equally weighted mean and the raw counts. Claim a consistent advantage over local peaks only if the review surface wins on **both** intervals.

Also report the number of predictions, within-four counts and median absolute depth error among finite crossings. Repeat the two-voxel check with margins of four and eight voxels, and on four-neighbor components of at least 32 rays with the primary margin. Show the largest component separately. Report unfavorable cases. Do not interpret these correlated rays as independent trials.

Secondary checks may examine distances to numbered surfaces and the corresponding PHerc. 139 intervals w045–w047 and w049–w051. The PHerc. 139 inventory has already given 5,026 and 3,075 eligible positions. Those intervals informed method development. Results there will be kept separate.

[Data credits](../../DATA_SOURCES.md)
