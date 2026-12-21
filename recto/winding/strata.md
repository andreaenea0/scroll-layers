# Fit several neighboring sheets in one CT depth field

[Strata](strata.py) uses a common depth coordinate for all the sheets in a box. Give it a grid of marks at the same X,Z sites, one column of Y coordinates per proposed sheet. It produces a TIFXYZ for each sheet, plus a report on whether each pair keeps a **strict order**. This is for patches that can be represented as graphs Y(X,Z). It cannot represent a fold that doubles back on the same ray.

[PHerc. 1203 results](strata-1203.md). With ten marks Strata trails Folio in transfer. With 45 it reaches 69.91% within four voxels against 47.81% for direct interpolation.

## Local use

Use the [Folio environment](folio.md#use-on-a-local-scan) and a native uint8 ZYX array or Zarr scan. Each CSV row is `X,Z,Y1,Y2,...` with no header. The X,Z sites must form a rectangular grid. Use increasing or unordered integer sites, unique pairs and spacings divisible by four. The first Z must be divisible by four and the Z span by eight. Use a new folder for the output.

- Include all four corner marks for each sheet. Optional marks can be absent, with an empty Y or `nan`. Omitted sites fall back to the plane interpolated from the four corner depths.
- Supply a half-open XY box with width and height divisible by eight and a margin for curvature. Allow at least 12 voxels around each mark and a 32-voxel scan margin in Z. Choose a box within which the full sheets are expected to stay.
- Keep a Y column associated with the same material. Sorting a row independently by its Y coordinates can silently change sheet identity. Check `order.json` before using any proposed pair together. The output includes conflicting candidates for inspection.

Example on PHerc. 1203 using the files generated below.

```sh
python3 -m recto.winding.strata local.zarr sites/marks-6848-10.csv trial \
    --xy-box 2432 4096 4224 4864 --volume-id 20250820131727
```

The candidates share X and Z sites at four-voxel pitch. Open them against the original CT. A strict order flag concerns the **output geometries only**. Two consistently separated graphs can still follow the wrong sheets. A missing order certificate can result from conflicting marks, numerical equality, clipping at the edge, a true fold or a duplicated reference.

## How it works

The [native CT field](folio_field.py) gives local normal projectors. We pool them on an eight-voxel lattice, smooth, propagate a positive Y direction through each tensor and integrate the resulting field with a free-boundary cosine solver. Fourteen updates alternate a global solve with bounded local normal stretch. A minimum positive slope makes the resulting depth monotone along Y. All layers share this calculation.

At every supplied mark, evaluate the local depth. Interpolate these coordinates in X and Z using bilinear weights, then invert on each Y ray. If two depth grids have strict order at all corresponding sites including filled sites, the same convex weights preserve that order. The inverse is increasing within the available range. The report checks strict separation on **all final float32 vertices** to catch ties after clipping or rounding. Bilinear interpolation between the common grid vertices preserves strict order as well.

## Development on a deformed pack

On six bands of PHerc. 1203 starting at Z 6848, the ten-site fit improved the within-four count from 41,880 for [Folio](folio-1203.md) to **69,057 of 190,630**. With up to 45 marks per sheet, this reached **141,928**. This includes positions near the extra marks. Twelve of 15 pairs had strict order. The remaining three had contradictory ordering at guide sites. No pair was discarded. These are development results. We tested several pooling widths, stretch and monotonicity settings, density weighting and local orientation corrections here.

## Fixed follow-up

Use the [original 14-band test](folio.md#fixed-transfer-test), six bands for development as above and eight for transfer at Z 6400 and 7296. We know the previous results including the baselines. This plan precedes the Strata measurements at the two additional heights. Use all eligible bands, including conflicts.

1. With **the same ten marks** as Folio, require more pooled hits within four voxels and lower mean distance on the eight other bands than Folio. Report every band, all three cumulative tolerances (2, 4 and 8), mark errors, order flags and orientation warnings. For each pair check that any consistent strict order at the sites is preserved in the output.
2. Repeat with grids of 5 × 5 and 5 × 9 sites. Use all eligible marks and report the count. Compare to bilinear interpolation of Y at the same marks, with the same four-corner fallback in Y. For every budget, report both the original interior and a second mask excluding sites within 40 voxels of an actual mark in XZ. Retain the original five X knots when measuring the nearest point within a guide interval.
3. Data selection, mark extraction, and scoring use the public auto-grown meshes. Fitting sees only CT and the specified marks. Mesh agreement does not certify sheet identity. The two transfer boxes come from the same scroll and some of the same meshes.

```sh
python3 -m recto.winding.strata_transfer local.zarr PHerc1203/segments/raw \
    --save-marks sites
```

[Evaluator](strata_transfer.py) · [Scan, mesh paths and credits](folio.md#fixed-transfer-test) · [Data terms](../../DATA_SOURCES.md)
