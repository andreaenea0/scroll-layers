# Recover a drifting trace with anchored profile flow

[Results for all 36 follow-up regions](results.md) · [Per-case numbers](results.json)

The edge of a surface may start on the right sheet and end tens of voxels away. This solver uses the change in depth profiles from one grid point to the next to estimate how far the proposed trace has drifted. It fits one continuous displacement field with the approved vertices fixed.

**Scope.** This version is for complete rectangular growth steps on PHerc. 139, scan 20250728140407, on a fine grid with about 5.07 voxels between vertices. It needs the public M7 surface prediction and sometimes the raw CT. The [browser and Node versions](../native.md) use a different CT correction, support a wider range of input shapes and do not require M7.

## Try the winding 35 recovery

From the repository root, use Python 3.10+ and a new directory. The [saved winding 35 input](w035.npz) contains only the approved coordinates and the original GrowPatch proposal. It reproduces [development region 1](development.md#winding-35-region-1). The assessment mesh, reader and labels are unnecessary for this example.

```sh
python -m pip install -r recto/flow/requirements.txt
python recto/flow/demo.py out-w035 --fetch cache
```

The example reads 40 M7 blocks and 93 native CT blocks, about 200 MiB in a fresh cache. Run `python recto/flow/demo.py out-repeat --offline cache` to repeat without network access. The original run produces the [coordinate digest](development.json) beginning `bb41728c`, with 4,800 approved vertices preserved, 14,400 corrected and 40 shifts beyond 32 voxels. `matches_example_xyz` checks the complete output grid for an exact match. Numerical library differences can change the last bits.

Compare `out-w035/proposal.tifxyz` and `out-w035/flow/review.tifxyz` at XYZ **4205, 3268, 4176**. The first is in a gap in the XY image at that slice. The review copy brings it back toward the reference. The entire result still needs inspection.

## Run on a proposal

Use Python 3.10+ and the two unmasked TIFXYZ directories on the same canvas. The approved coordinates must be unchanged in the second directory. For the [GrowPatch benchmark](../refit.md), use the supplied `sheet` as the first argument and the output `surface` as the second. The added rectangle must be adjacent to at least four complete columns of approved vertices. Choose the grid edge that grew. Use a new destination.

```sh
python -m pip install -r recto/flow/requirements.txt
python recto/flow/fit.py approved.tifxyz grown/surface right out-flow --fetch cache
```

This runs on a CPU. `--fetch` reads native tiles from the Vesuvius Challenge open bucket. The server sees the block locations and your network address. Neither input directory is uploaded. Switch to `--offline cache` to use only cached tiles. Optional `--m7` and `--ct` take complete local Zarr v2 roots. Missing keys in a complete local store have fill value zero. Point the cache option at a partial download instead. Memory use grows with the strip area. Try a small patch first.

Load `out-flow/review.tifxyz` as a separate surface in the same scan. In `out-flow/result.json`, `largest_xyz` gives the focus point for the largest change. Inspect that change, the join and the far edge. `outside_profile` counts changes beyond the sampled ±32 voxels. Those displacements depend on the integrated field. `nonpositive_face_dots` counts triangles whose area vector turns through at least 90° or becomes degenerate. Even zero does not rule out jumps or self-intersections. Recompute any auxiliary attributes that depend on the coordinates.

## Method

The [solver](solve.py) uses the last 40 approved columns or as many as are available. For each grid point it samples a 65-voxel profile along the normal of a smoothed copy of the input. When mean M7 support at the new vertices is below 90 on the 0–255 scale, it switches the entire fit to raw CT. This rule was developed on the [24 previously studied regions](../reading.md). Only one of those regions used the CT branch.

For a pair of adjacent profiles, a small relative depth change produces an intensity difference proportional to their average depth derivative. The solver estimates relative displacement by weighted least squares across depth. It caps the local estimate and weights the corresponding edge by its derivative energy. A sparse global solve fits all horizontal and vertical differences together, fixing the approved displacements at zero. Each pass narrows the depth window around the previous estimate. Small local shifts can therefore add up to a change greater than the spacing between two sheets.

All settings are fixed in the source. There is no model training, use of ink labels during fitting or optimization against a held-out surface. The solver can drift when the neighboring profiles are ambiguous. It estimates a normal displacement only and cannot undo a distorted surface parameterization.

[Follow-up protocol and 36 input strips](windows.md) · [Data credits](../../DATA_SOURCES.md) · [CLI](fit.py)
