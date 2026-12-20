# Identifying an intervening sheet on PHerc. 139

## Question

Can two registered surfaces bracket a useful proposal for a missing winding? How often does the tool invent an extra surface when the two windings are adjacent?

This protocol and the accompanying solver precede the new winding-removal and negative-control runs. This is a within-scroll experiment. These meshes are public. We have inspected their availability, dimensions, hashes and some geometry, and have used parts of this scroll in other experiments. This is neither a blind trial nor an unseen-scroll test. The winding indices and input coordinates are fixed in [inputs.json](inputs.json).

## Cohorts

- The application is the interval from w045 to w047. Never use w046 to fit it. The published w046 has a major overlap with w045. It cannot serve as the reference for this application.
- Development removals are 29, 33, 39, 44, 48, 55 and 58. The decision threshold, depth bias and smoothing were selected with development data. Pair 44–45, pair 47–48 and other nearby intervals informed exploratory checks.
- Test removals are **24, 26, 28, 30, 32, 34, 36, 38, 40, 52, 54 and 56**. For target i, provide only i−1, i+1 and the public M7 volume. Store all proposals before using i to score them. No attempt to crop the public target to a predicted overlap. Segments vary in extent and can themselves be wrong.
- Negative controls use **23, 25, 27, 29, 31, 33, 35, 37, 39, 51, 53 and 55** as lower indices, each paired with the next index. The test assumes these nominally consecutive pairs contain no extra complete winding. Gaps, local overlaps and catalog errors can violate this assumption. Count each triggered pair as a false proposal. Some controls reuse a mesh from another pair. Do not treat vertices as independent replicates.

The solver does not receive winding numbers. It uses the geometry and profiles. An active ray reaches the upper grid with a positive normal cosine over 0.35, residual below 0.05 voxel and span in (4, 80). At least half of all active rays must have an M7 peak of at least 128, separated from both flanks by at least 5 sampled voxels and more than 50 intensity units above the higher of the two intervening minima. Otherwise return no surface.

## Primary endpoint

Use the **mean of the 12 per-winding fractions of all valid target vertices within two native Euclidean voxels of the review mesh**. Two voxels are 18.724 µm. An abstention scores zero. No exclusions for difficult folds, weak evidence or a failed gate. Report any run failures. For each mesh triangulate complete quads on the top-left to bottom-right diagonal. Search all triangles using a bounding volume hierarchy. Partial quads contribute no triangles.

Compare against both directions of [VC3D](https://github.com/ScrollPrize/villa/tree/728f25be9a086c530cfaed82836b3da0036dc1db) `vc_grow_seg_from_seed` in `gen_neighbor` mode, separately. Run outward from i−1 and inward from i+1. Use the same M7 Zarr, fill enabled, interpolation window 5, maximum distance 200, minimum clearance 4, spike window 2, one thread and RNG seed 0. The mode and geometry parameters follow the metadata of the original w046. We use a whole seed without the historical copy mask. These are new controls in the public 9.362 µm grid. They are not a replay of the original segmentation process. Each native run has only one flank. Our method requires two.

Also compare two methods with **both flanks** and the same rays. The first takes the midpoint. The second selects a local integer depth using M7 smoothed at σ 0.85 and a quadratic penalty for deviation from the midpoint, without pooling or face filtering. Both require span ≥8. Their code is in [evaluate.py](evaluate.py). Compare every method separately including the local alternative, even when differences are small or negative.

Report reverse agreement within two voxels, their harmonic mean, both directions within four voxels, surface area, and the number of cases improved. A zero denominator gives zero agreement. Distances are geometric agreement with registered meshes. Neither exact sheet identity nor the presence of ink follows from a high score.

## Application and independent check

Keep the w045–w047 result separate. Quantify complete candidate quads for which all four vertices lie over four native voxels from each of the published w045, w046 and w047 surfaces. Call that non-overlapping geometry. It is not necessarily new papyrus. Report the full and stricter outputs separately.

Use the [independently registered fine-scan labels](https://github.com/7jycwjmbfn-eng/pherc0139-physical-audit/releases/tag/v1.0) after fixing the geometry. The label grid is at twice the native voxel spacing. The label metadata and release description informed this plan. No label values were used to fit the solver.

- Sample each active ray in steps of one **native** voxel through the bracket, taking the nearest label cell. Restrict to rays inside the valid label domain along the entire bracket. Report counts for all usable rays and the subset retaining a candidate point.
- On a ray require a centerline at least six native voxels from each endpoint, with a valid non-material sample on each side inside the bracket. Test whether a predicted crossing is within four native voxels of such a centerline. Count missing crossings as misses for the all-ray comparison. Also give centerline proximity without the separation criterion. This tests local support along the ray.
- Compare review, stricter output, midpoint, local M7, both VC3D directions and the flanks. Translate the bracket and proposed points by +128 native voxels in X at fixed Z as a density control. Report the common valid footprint for real and shifted rays. Also measure known removal cases that intersect the independent scan. Report the number of usable rays for each.
- Cross-scan registration, small gaps below label resolution, and centerline errors limit this check. The labels carry no winding identity. A strong result cannot rule out a switch at a contact. Any subsequent continuity study is exploratory and should include a deliberately switched control.

The independent labels archive is `labels0139_L1.tar`, SHA-256 `42fe53b760c2c9347d9f215bafa68beec8e96121d03549dab56a52a9a0a9e8dd`. Credit and licensing are in [DATA_SOURCES.md](../../DATA_SOURCES.md).
