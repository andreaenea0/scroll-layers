# Trace a connected sheet through scattered marks

A volunteer can mark a difficult patch at **different heights, in any order**. This command uses their 3D points plus the original CT to produce one editable [TIFXYZ](ink-span.md). Neither an axis nor a reader is required. A second reader is optional. This is a local method for one face of a sheet that can be represented as a height graph.

[Optional refinement between marks](ink-slope.md) · [Results on three scrolls](ink-tie-results.md) · [Solver](ink_tie.py) · [VC3D coordinate checks and overlap tests](test_tie.py) · [Evaluation](ink_tie_testbed.py) · [One-point and automatic variants](ink-span.md)

## Local use

Use the [CPU setup](hunt-demo.md#install). Identify a few points on the **same face** in the original CT. Spread the points in two directions over the intended patch. Include the areas where two layers approach each other. Export one VC3D point collection as JSON version 1. Supply the actual scan ID when the scan has no volume declaration.

```sh
python3 -m unittest recto.winding.test_tie
python3 -m recto.winding.ink_tie scan.zarr review \
    --collection points.json --volume-id YOUR_SCAN_ID
```

- Supply a local level-zero uint8 ZYX array in Zarr or NPY format. For a headerless CSV of native X,Y,Z triples use `--csv marks.csv` in place of `--collection points.json`. Both accept fractional coordinates. A VC3D collection without scale information is assumed native. For a different scale, declare the stored units per native voxel with `--point-scale`. A conflicting declaration stops the run.
- Use small boxes. Leave at least 16 voxels of margin to the outermost scan boundary. We cover the marks plus an optional `--margin` of 64 voxels by default, using complete overlapping 256³ tiles at stride 192. The requested margin may shrink for a finite input. The volume and memory cost grow with the full enclosing box.
- Load `review/sheet.tifxyz` over the scan in VC3D. Check the original CT between marks and outside the marked region. `sheet.json` includes the maximum mark error. `surface.tif` is a raw CT cut half a voxel from the surface, and `valid.tif` gives its support. Add `--v4 cache/reader-v4.pth` and optionally `--fetch-weights` for `ink.tif` from Reader V4. The image position (2r, 2c) corresponds to TIFXYZ vertex (r, c).
- Use a new output folder each time. If marks disagree or the surface leaves the CT, split the box and check each face independently. A fitted surface can still jump between layers even if it passes through every mark.

## How it works

The physical height of a folded sheet may vary substantially between marked points. We estimate a common [layer coordinate](ink-span.md#method) from the CT and interpolate **that coordinate at the marks** by a thin plate spline in the two tangent directions. We then find each required crossing in the original CT coordinate system. With one mark we hold depth constant. For a nearly collinear set we use linear interpolation along its leading direction, clamped outside the marked range.

We fit a small correction jointly at all marks to handle discretization of the triangular mesh. The solver rejects excessive corrections and unsupported roots. It removes abrupt steps and keeps the component of complete quads connected to the first mark. After float32 rounding in native coordinates, the surface has to reproduce every mark within 0.02 voxels or the fit fails. The mesh can extend beyond the marks. Review that extrapolation especially carefully.

The `--direct` control uses the same projection, points, interpolation, correction and validity rules. It interpolates physical height directly. Both methods get a global projection axis from CT. Only the depth method uses the local integrated normal field in fitting the surface.

## Three-panel test

We know earlier [Ink First](ink-first.md) and [Ink Span](ink-span.md) results as well as preliminary interpolation residuals for 9B and 500P2. We tried a prototype in eight boxes on PHerc. 211. The following comparison specifies the full evaluation before scoring the marked meshes on these panels. **This is development evidence.** The simulated marks are precise and the panel footprints come from published references.

1. Reuse all 36 tiles and 522,481 eligible cells. Supply 3, 6 or 12 simulated marks **per panel**. Start at the site nearest the XYZ centroid. Take the farthest from that site, then the farthest from their line. Each subsequent mark maximizes the distance to the nearest selected mark. Select without ink labels. These nested sets use the spatial extent of the known reference. The solver receives the marks, tile origins and CT normals. It receives no ink votes, reader scores or other reference positions.
2. **Primary comparison at six marks.** At four voxels require both higher mean largest connected reference area within tolerance and higher mean [average precision with missed positives](ink-first.md) than direct interpolation. Require the larger connected area on at least two panels. Average panels equally. Keep unsuccessful fits with zero credit.
3. Also score the same measures at two and eight voxels, and all three mark budgets. At four voxels report the fraction of labelled positions reached and the ink results at Euclidean distances of at least 64 voxels from every mark. Report losses. Use the same triangular correspondence, Reader V4, reference-quad area and crossing-pair counts as [Ink Span](ink-span.md#three-panel-comparison).
4. The comparison reuses the fixed, sometimes irregular tile set for both solvers. The local command instead constructs a rectangular box from your marks. This comparison measures no labor cost or transcriptions.

Follow [Ink Span reproduction](ink-span.md#reproduce-the-comparison) to prepare the fixed tiles. Then run

```sh
python3 -m recto.winding.ink_tie_testbed first/crops-ridges span-trial tie-trial \
    --offline cache --v4 cache/reader-v4.pth --export
```

Use a new folder for changed inputs or code. Only use `--export` from the start if you need local copies of each mesh. The evaluation caches one result at a time. For a single panel append `--only PHerc0841`.

CT by [Angelotti et al.](https://scrollprize.org/data#how-to-cite), meshes and labels via [HTC682 and the Vesuvius teams](https://github.com/HTC682/ink-in-3d/blob/e6c80d47f83d19d056ad8aad7da31a146c3afa03/SOURCES.md). Labels may include model-assisted refinement. See the [open provenance question](https://github.com/ScrollPrize/villa/issues/3057). Optional [Reader V4](https://huggingface.co/domenicor046/reader-v4) by Domenico Russo. Our code is MIT. Derived data and measurements are [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). [Sources](../../DATA_SOURCES.md).
