# Folio — trace a long strip from paired marks

You can follow a sheet on two separated XY slices but need the surface in between. Mark the same places along the two contours in order. **Folio** traces between those marks, fits the whole strip to the 3D scan, then checks the side of the CT edge sampled by the marks. It works across multiple turns without a scroll axis, reader, model weights or input mesh. The result is a continuous TIFXYZ proposal. Inspect it in XY before relying on it.

## Use on a local scan

Use Python 3.12 with NumPy, SciPy, tifffile, Zarr 3 and opencv-python-headless. Our development runs use versions 2.3.5, 1.17.0, 2026.12.12, 3.4.2 and 5.1.0.95 respectively. From the repository root:

```sh
OPENBLAS_NUM_THREADS=1 python3 -m recto.winding.folio scan.zarr marks.csv strip.tifxyz \
    --volume-id 20250821151803
```

- Give a local ZYX uint8 array or a group with array `0`. Use the original level-zero XYZ coordinates and your volume ID. The example ID is PHerc. 211.
- Write one pair per CSV line without a header, in the order `X0,Y0,Z0,X1,Y1,Z1`. Every first point is on one constant Z slice. Every second point is on another slice at least eight voxels higher with a spacing divisible by four. Leave at least 32 slices of CT on either side. Use both outer endpoints. Follow the same face and the same direction in each row.
- Start with a few hundred voxels between marks on gentle arcs. Add closer pairs on either side of a sharp turn and at its tip. The order and correspondence matter. A missed winding can produce a plausible-looking surface on the wrong sheet.
- Use an empty target path. Load the output via **File → Object Store → Import from Folder** in VC3D on the same scan. `trace.json` reports the grid shape, area in squared voxels, changes in orientation and guide intervals to inspect. Interval 1 joins the first two pairs. Large endpoint misses indicate that CT traces from opposite directions failed to meet. A small miss cannot rule out a layer switch.

For an unusually curved strip give a wider `--xy-box X0 Y0 X1 Y1`, with the upper bounds excluded and both dimensions divisible by four. The default adds a margin around the marks. Keep the **entire** strip and surrounding CT inside the box. Work one band at a time. Memory use grows with the box area, band height and number of marks. Use native scans near 9 µm. All distances in the algorithm are in voxels.

## How it works

The [edge tracer](folio.py) follows local XY orientations both ways and blends paths of equal fractional length. It uses cubic interpolation for short chords and when the two estimates miss the opposite mark by over 32 voxels. It allocates matching columns by the estimated lengths of the two arcs. A linear loft of those curves initializes the interior.

The [3D field](folio_field.py) combines two phases of CT derivatives in each four-voxel cell. It pools structure tensors with an eight-voxel Gaussian, then stores a confidence-weighted projector on the dominant normal. The fit alternates between measuring normal displacement along the grid edges and solving for a field of XY displacements. A cosine solve keeps the guides fixed. An independent integration along Z with zero endpoint drift supplies half of each update. Finally the paired marks indicate which side of a local contrast transition the surface should follow. The solver searches six voxels either way for a consistent transition and tapers the correction to zero at the marks.

## Development strip

[Reconstruct the PHerc. 211 strip and measure its ink map](folio-211.md).

On a previously published part of **PHerc. 211**, 56 simulated marks at Z 8608 and 9024 produced a 105 × 1,445 grid spanning 2.17 cm² in about 22 seconds on a shared CPU machine. We used the public mesh to simulate the marks, including denser guidance at difficult bends. The marks and the parameter choices benefited from development on this strip. This is a feasibility demonstration. We next test a different scroll with uniformly spaced marks.

[Results on PHerc. 1203](folio-1203.md). Folio leads both interpolants in all 14 eligible bands. Most interior points still miss at four voxels and nine grids trigger orientation warnings.

## Fixed transfer test

This plan and the [scoring program](folio_transfer.py) precede running the fit on **PHerc. 1203**. We have used this scroll before and inspected mesh extents, CT availability and eligibility. The public surfaces were themselves grown by software and can overlap, disagree or contain errors. Agreement with them is a geometric proxy.

1. Use [the native volume](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc1203/volumes/20250820131727-9.362um-1.2m-113keV-masked.zarr/0/.zarray) with X in [2432,4224) and Y in [4096,4864). Use the ten named [raw meshes](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/index.html#PHerc1203/segments/raw/) listed in the code. Each had over 4,000 vertices in the interior of a locally available scan box.
2. Intersect each mesh at X 2560 through 4096 on a four-voxel grid. Use three 416-voxel high bands starting at Z 6400, 6848 and 7296. Split reference quads along the top-left to bottom-right diagonal. Keep unique Y intersections at least 24 voxels inside the box. Eligibility requires 70% coverage and all ten guide points. **14 of 30** mesh bands qualify (5, 6, 3 by height). Each receives five marks along each boundary at a spacing of 384 in X, no extra bend marks.
3. Compare a cubic curve through the marks at each end with linear interpolation in Z, the linear loft of the CT edge traces and the full method. Match the mark columns across methods. Measure Euclidean XY distance to the nearest point of the corresponding output arc at the same Z, within the same interval of marks.
4. **Primary outcome.** At least 40 voxels from both ends in Z, count hits within four voxels over all **452,429** eligible positions. Require Folio to beat both controls. Report two and eight voxels, all eligible positions including the ends, area and orientation diagnostics. Count overlaps as separate comparisons. Do not treat different reference grids as independent samples or sum them as unique area.

```sh
OPENBLAS_NUM_THREADS=1 python3 -m recto.winding.folio_transfer scan1203.zarr PHerc1203/segments/raw
```

The second argument holds the ten original `auto_grown_*` subdirectories with X, Y and Z TIFF files. Measurements use the [open data](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/LICENSE.txt) under CC BY-NC 4.0 for the Vesuvius Challenge. [Data credits and terms](../../DATA_SOURCES.md).
