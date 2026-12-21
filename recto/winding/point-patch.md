# One point to a bounded CT patch

From one **integer XYZ** mark, extract an editable 33 × 33 TIFXYZ patch from just 145³ native voxels. Point Patch uses the local CT, without an ink model, a scroll axis, other marks or a precomputed surface. The output has a four-voxel pitch in the projection plane. Every horizontal and vertical edge in the fitted mesh is shorter than six voxels in exact arithmetic.

[Use a single 128³ chunk in JavaScript](point-128.md) · [Results and controls on four scrolls](point-128-results.md)

## Use it

Use Python 3.11 or later with NumPy, SciPy, tifffile, OpenCV and Zarr. Start from the repository root in an environment with these dependencies. On a 145³ uint8 ZYX crop, the mark is at its center.

```sh
python3 -m recto.winding.test_point_patch
python3 -m recto.winding.point_patch crop.npy point.tifxyz --xyz 72 72 72
```

For a complete local level-zero Zarr or a group with array `0`, use the coordinates in the original scan. Leave a margin of 72 voxels on every side. Choose `x y z` on a visible sheet in VC3D.

```sh
python3 -m recto.winding.point_patch scan.zarr patch.tifxyz --xyz "$x" "$y" "$z" --volume-id "$volume"
```

Use a new folder. Open the patch on the **same coordinate system** as the input. The first example therefore has crop-local coordinates. `trace.json` reports the projected depth axis, mark error, edge length and local orientation warnings. Inspect the result in neighboring slices. The output always spans the full projected square. It can extend across a tear, on masked CT, into empty space or to the wrong sheet. The edge bound also flattens steep bends. Place another point or use [Ink Trace](ink-trace.md) if the chosen depth axis fails to describe the fold.

## What changes

In [the first comparison with One Point](one-point-results.md), Ink Trace recovered more complete cells within two voxels but fell behind when long edges also counted as failures. Point Patch constructs the patch directly in the frame used for marking.

1. Choose the projection axis with the largest absolute component of the local principal gradient direction, following [Zeel Patel's CT-only choice](https://github.com/Kapersky1337/one-point/blob/ba6eef2164b5d771637525a1cb017091282730b9/bench.py#L39-L47). Initialize a tangent plane through the center. All further steps use only the crop.
2. Fit two slopes per location from local gradient covariances. Alternate sampling those slopes on the current surface and solving a two-dimensional cosine-domain gradient fit with a curvature penalty. Restore the exact central height at each pass.
3. Slide through 13 offsets, scoring the local intensity profile against the marked neighborhood and its signed contrast. Use a weighted displacement with a taper to zero at the mark.
4. Clip heights to the cone reachable from the center. Average the upper and lower slope-limited envelopes computed by sweeps along both grid axes. Each two-voxel step can change height by at most 2.22, so a four-voxel edge is at most √(4² + 4.44²) ≈ 5.98 voxels. The construction guarantees a graph in the chosen frame. It cannot establish whether a path stays on the marked sheet.

[Implementation](point_patch.py) · [Synthetic checks](test_point_patch.py)

## Fixed second-group test

We know the full results of the [earlier comparison](one-point-results.md), including the counts for the reference methods and Ink Trace. Point Patch was developed on the first group. At the time of this plan, we had measured the new method on 20 eligible first-group crops, 4,161 of 7,615 fixed cells within two voxels with all edges at most six. Joint scored 3,296. The second group's new Point Patch scores have not been computed. This is a follow-up on known data.

- **Primary.** On all 27 eligible crops in Patel's second list, require more `safe2` hits than both joint (4,942) and shared-context Ink Trace (4,964). The primary denominator remains 13,697 complete cells. These are the same nine-probe checks and the same original three-method support as in [the initial protocol](one-point.md). Require every edge to be at most six voxels. Unknown labels fail.
- Report the first group as development. On both groups include all attempted cells, one- and three-voxel thresholds, points, edge counts and scores on common support. The point check also uses the intervening two-voxel rows of the fitted height grid. Complete cells use the exported four-voxel grid. No labels enter prediction after the seed is selected.
- Use the existing [pinned evaluator and data](one-point.md#reproduce). The bounded mode replaces the fourth method. It checks that the projected rays are identical to the published ones.

```sh
python3 -m recto.winding.one_point_eval ONE_POINT CACHE --context bounded --set second
python3 -m recto.winding.one_point_eval ONE_POINT CACHE --context bounded --set first
```

[Credits and data terms](one-point.md#reproduce). Credit Zeel Patel for One Point, EduceLab, University of Kentucky, Parsons et al., EduceLab-Scrolls, the Vesuvius Challenge and the surface annotators for the evaluation. The original software is MIT. Keep the data and any scan content local.
