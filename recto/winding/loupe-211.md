# One click on PHerc. 211

To check the [Loupe grid](ink-loupe.md) we simulated eight clicks on a public surface. In a neighborhood of radius 160 native voxels, **27,609 of 34,505** sampled reference positions were within four voxels of the curved grid (80.01%). With the same point and CT-estimated tangent plane it was **10,274** (29.78%). All eight comparisons favored the curved grid by this measure. One site showed a much worse tail of large errors.

This is a development check on one known strip. We inspected the first example before extending the measurement to the other seven locations. The column indices were previously used for experiments with [Ink Span](ink_span.py) at a different Z. The tangent plane is a simple control. This comparison does not establish an advantage over every other surface solver. The reader has no influence on the grid, and the scoring step uses no ink predictions.

## All sites

We took the published mesh at Z 8928, selected the columns below and rounded the marks to integers. Each fit received just that native point, the CT volume and a common convention for orientation. We used the default 448 × 448 field. We compared both grids on the same reference positions, with repetitions where neighborhoods overlap.

| Column index | Positions at radius 160 | Curved within 4 | Tangent within 4 | Curved p95 distance | Tangent p95 |
|---|---:|---:|---:|---:|---:|
| 120 | 4334 | 2857 | 747 | 9.55 | 30.99 |
| 330 | 4256 | 4111 | 2153 | 3.70 | 14.33 |
| 490 | 4808 | 3112 | 837 | 50.37 | 28.51 |
| 700 | 4291 | 2914 | 892 | 8.41 | 34.25 |
| 780 | 4254 | 3310 | 1057 | 8.15 | 37.22 |
| 940 | 4015 | 3328 | 1455 | 6.32 | 26.57 |
| 1120 | 4232 | 3996 | 1093 | 4.13 | 26.12 |
| 1300 | 4315 | 3981 | 2040 | 4.47 | 19.54 |

At index 490 the curved grid misses part of the sheet badly, with a 95th percentile distance of **50.37 voxels**. A good match near a click can coexist with a large excursion. Inspect the edges and follow the same face through the CT.

| Radius | Positions | Curved within 4 | Tangent within 4 | Sites improved |
|---|---:|---:|---:|---:|
| 80 | 9606 | 90.18% | 58.40% | 8/8 |
| 160 | 34505 | 80.01% | 29.78% | 8/8 |
| 192 | 46990 | 76.30% | 25.19% | 8/8 |

## How to measure

The [replay](loupe_211.py) uses the [same public XY intersections](folio_211.py) at Z 8608 through 9024 in steps of four. Column indices are zero-based in the interpolated array starting at source column 6 at steps of 0.2. Take ±60 indices around the center and include reference samples inside a 3D ball at the given radius. The sampled strip ends sooner on the high-Z side and the ball can cross a fold.

For every reference position, find the 16 grid cells with nearest centroids. Split each along the upper-left to lower-right diagonal. Use the smallest Euclidean distance to these 32 triangles. This local approximation gives an upper bound on the distance to the entire grid. It cannot certify the identity of a sheet. The metric measures reference coverage and does not penalize extra grid area. Four native voxels here are about 37 µm.

[Counts at two, four and eight voxels, medians and p95](loupe-211.json). Use the [Loupe setup](ink-loupe.md#try-pherc-211) and download [x.tif](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0211/segments/20261028201525-crop1711-lines123-v9/mesh/20261028201525-on-20250821151803-9.362um.tifxyz/x.tif), [y.tif](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0211/segments/20261028201525-crop1711-lines123-v9/mesh/20261028201525-on-20250821151803-9.362um.tifxyz/y.tif), [z.tif](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0211/segments/20261028201525-crop1711-lines123-v9/mesh/20261028201525-on-20250821151803-9.362um.tifxyz/z.tif) into one folder. Their hashes are checked before use.

```sh
python3 -m recto.winding.loupe_211 /path/to/20261028201525-on-20250821151803-9.362um.tifxyz cache --fetch
```

The development run reused cached CT blocks where available and streamed missing blocks. Credit Angelotti et al., *Vesuvius Challenge – CT Scans of Herculaneum Papyri*, the Vesuvius Challenge and the PHerc. 211 tracers. [Data terms](../../DATA_SOURCES.md). Derived measurements CC BY-NC 4.0.
