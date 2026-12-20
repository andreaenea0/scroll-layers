# Recovering a trace that went into air

[Results for all 36 follow-up regions](results.md) · [Per-case numbers](results.json)

In one of our [first 24 reader comparisons](../reading.md), many of the sample locations lay in a gap in the papyrus. Reader V4 ranked ink below background more often than chance on that crop. A small depth recalibration left the gap in place. We used this failure to develop [anchored profile flow](README.md), which can accumulate small relative shifts along the surface into a large change at its edge.

**This is a development study.** We saw the scores and inspected alternative traces before choosing the method. We used no assessment mesh, ink labels or reader scores as solver inputs. The [follow-up protocol](windows.md) covers a separate set of locations.

## Winding 35, region 1

| Registered reference | GrowPatch · 26.97 | Profile flow · 75.91 |
|:---:|:---:|:---:|
| ![Registered reference surface](../../evidence/flow1-surface-0.png) | ![GrowPatch surface](../../evidence/flow1-surface-1.png) | ![Profile flow surface](../../evidence/flow1-surface-2.png) |
| ![Registered reference at Z 4176](../../evidence/flow1-xy-0.png) | ![GrowPatch at Z 4176](../../evidence/flow1-xy-1.png) | ![Profile flow at Z 4176](../../evidence/flow1-xy-2.png) |

At Z 4176, the amber trace passes through a low-attenuation gap. The green trace runs close to the cyan reference. Compare the fibers reappearing across the middle of the render. The top right remains dark. The mean M7 value on the proposed extension was 20.29 on a 0–255 scale. This is the only one of the 24 cases that triggered the raw CT branch.

| Measurement | GrowPatch | Persistent refit | Profile flow |
|:---|---:|---:|---:|
| Points within two voxels of the reference | 2,147 | 2,666 | 7,007 |
| Missed or at least half a winding spacing away | 61.94% | 59.53% | 9.98% |
| Reader V4 average precision | 42.35 | 41.94 | 86.42 |
| Reader V4 AUROC | 45.50 | 47.61 | 91.56 |

[Run this example](README.md#try-the-winding-35-recovery) with the actual input coordinates. The method moves some points by as much as 32.49 voxels. Only 48.66% of the 14,400 target points end up within two voxels of the reference. The reader can recover useful signal even when the surface still needs manual work.

## Across all 24 cases

All three methods start with the same GrowPatch trace. Each row averages the regions equally. Geometric scores and reader metrics use a 0–100 scale. The benchmark gives full credit up to two voxels and tapers to zero at half the nominal winding spacing. The stricter counts are reported separately.

| Method | Score | Within one | Within two | Missed or far | Reader AP | AUROC |
|:---|---:|---:|---:|---:|---:|---:|
| GrowPatch | 84.71 | 45.78% | 68.73% | 8.68% | 87.637 | 88.981 |
| Persistent refit | 85.10 | 38.90% | 67.11% | 8.21% | 87.702 | 89.095 |
| Profile flow | 89.44 | 47.65% | 72.79% | 4.17% | 89.932 | 91.423 |

* **Geometry.** The score improved in 17 regions and fell in seven. The two-voxel count went from 237,529 to 251,549 out of 345,600. Every approved vertex stayed fixed across all 115,200 input points. The masks were identical. The missed-or-far fraction fell substantially on a few hard cases, but rose in 13 regions.
* **Ink.** Average precision (AP) rose in 13 regions and fell in 11. The largest AP loss was 1.74 points in region 20. Removing the largest rescue, region 1, leaves a gain of **0.48 AP points** and **2.81 geometric points** across the remaining 23. The 2,077,666 annotated pixels include 877,127 marked as ink. These are spatially correlated observations. The network may have seen the labels during training.
* **Inspection.** There were zero nonpositive corresponding triangle normal dot products. The displacement exceeded the ±32-voxel support at 40 sites in region 1 and 1,716 in region 12. The solver integrates local shifts, so these points need particular care. The triangle check cannot establish sheet identity.

The reader comparison uses a fixed pixel correspondence taken from the original GrowPatch surface. In region 1 the median matching distance was 12.81 voxels. The same addresses were used for all three renders, including repeated matches. Errors in the parameterization limit how directly this measures the intended material. AP concerns existing annotations. No new reading is claimed.

## Other recoveries and a regression

The panels below show the next two largest geometric gains and the largest loss. Images show CT intensities on each mesh and the corresponding mesh intersection on a native XY section. All columns use the same intensity window of 36–178. The rendered strip covers columns 40–171 and rows 52–171, with 12 approved columns on the left. The extension is nominally 5.7 mm square. Each 216 × 128 voxel XY crop is centered on the rounded reference coordinates at grid row and column 112 and displayed at 2×. A section checks one location, so use the full metrics to assess the rest of the patch.

### Winding 40, region 12

| Registered reference | GrowPatch · 55.70 | Profile flow · 83.73 |
|:---:|:---:|:---:|
| ![Registered reference surface](../../evidence/flow12-surface-0.png) | ![GrowPatch surface](../../evidence/flow12-surface-1.png) | ![Profile flow surface](../../evidence/flow12-surface-2.png) |
| ![Registered reference at Z 6103](../../evidence/flow12-xy-0.png) | ![GrowPatch at Z 6103](../../evidence/flow12-xy-1.png) | ![Profile flow at Z 6103](../../evidence/flow12-xy-2.png) |

The missed-or-far fraction fell from 36.85% to 7.76%. The largest displacement was 40.70 voxels. AP rose from 89.55 to 90.52.

### Winding 41, region 18

| Registered reference | GrowPatch · 47.72 | Profile flow · 59.85 |
|:---:|:---:|:---:|
| ![Registered reference surface](../../evidence/flow18-surface-0.png) | ![GrowPatch surface](../../evidence/flow18-surface-1.png) | ![Profile flow surface](../../evidence/flow18-surface-2.png) |
| ![Registered reference at Z 7583](../../evidence/flow18-xy-0.png) | ![GrowPatch at Z 7583](../../evidence/flow18-xy-1.png) | ![Profile flow at Z 7583](../../evidence/flow18-xy-2.png) |

The correction still misses or lies far from a quarter of the target. Several reference features in the lower half remain absent.

### Winding 40, region 14

| Registered reference | GrowPatch · 76.63 | Profile flow · 71.47 |
|:---:|:---:|:---:|
| ![Registered reference surface](../../evidence/flow14-surface-0.png) | ![GrowPatch surface](../../evidence/flow14-surface-1.png) | ![Profile flow surface](../../evidence/flow14-surface-2.png) |
| ![Registered reference at Z 6456](../../evidence/flow14-xy-0.png) | ![GrowPatch at Z 6456](../../evidence/flow14-xy-1.png) | ![Profile flow at Z 6456](../../evidence/flow14-xy-2.png) |

The flow correction loses 5.16 geometric points. The prominent dark band shifts away from its original position. AP rises by 7.04 points despite the geometric loss. A better reader score alone cannot certify that the right sheet was traced.

## All regions

G is GrowPatch, Carry uses the persistent refit, Flow uses the new solver. Δ G is the change in geometric score from G to Flow. The ≤2 columns are percentages of all target grid positions. Max Δ is the largest absolute displacement of the flow fit. [Per-region measurements and coordinate hashes](development.json) include diagnostics and reader matching distances.

| ID | Winding | G | Carry | Flow | Δ G | G ≤2 | Flow ≤2 | G AP | Carry AP | Flow AP | Signal | Max Δ (vx) |
| ---: | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- | ---: |
| 0 | w035 | 94.11 | 93.71 | 94.78 | 0.67 | 77.20 | 71.19 | 94.70 | 93.75 | 93.81 | M7 | 8.9 |
| 1 | w035 | 26.97 | 30.86 | 75.91 | 48.94 | 14.91 | 48.66 | 42.35 | 41.94 | 86.42 | raw CT | 32.5 |
| 2 | w035 | 85.38 | 83.66 | 83.60 | -1.78 | 62.44 | 60.26 | 92.84 | 93.88 | 93.17 | M7 | 5.8 |
| 3 | w035 | 78.46 | 76.64 | 87.41 | 8.95 | 62.90 | 68.35 | 96.14 | 92.84 | 94.90 | M7 | 21.5 |
| 4 | w035 | 90.41 | 89.55 | 90.07 | -0.34 | 68.90 | 68.32 | 92.08 | 92.89 | 92.30 | M7 | 4.1 |
| 5 | w035 | 80.64 | 83.62 | 87.77 | 7.13 | 55.51 | 66.92 | 86.66 | 89.14 | 89.06 | M7 | 24.3 |
| 6 | w039 | 94.56 | 95.50 | 95.71 | 1.15 | 79.35 | 82.21 | 78.32 | 78.16 | 76.59 | M7 | 3.0 |
| 7 | w039 | 86.84 | 80.16 | 92.02 | 5.18 | 66.55 | 74.40 | 89.32 | 88.38 | 88.35 | M7 | 26.7 |
| 8 | w039 | 91.79 | 91.83 | 91.48 | -0.31 | 71.22 | 71.40 | 92.58 | 92.22 | 92.04 | M7 | 2.7 |
| 9 | w039 | 88.26 | 90.34 | 91.37 | 3.11 | 64.60 | 70.66 | 84.07 | 84.65 | 85.63 | M7 | 3.3 |
| 10 | w040 | 94.90 | 94.34 | 94.59 | -0.31 | 89.38 | 86.44 | 96.07 | 95.41 | 95.54 | M7 | 4.9 |
| 11 | w040 | 98.78 | 98.45 | 99.17 | 0.39 | 90.98 | 95.28 | 88.91 | 90.66 | 88.65 | M7 | 2.0 |
| 12 | w040 | 55.70 | 59.83 | 83.73 | 28.03 | 40.43 | 65.94 | 89.55 | 90.25 | 90.52 | M7 | 40.7 |
| 13 | w040 | 85.68 | 85.79 | 86.30 | 0.62 | 60.74 | 63.77 | 92.31 | 93.19 | 90.57 | M7 | 8.6 |
| 14 | w040 | 76.63 | 80.03 | 71.47 | -5.16 | 57.90 | 54.28 | 54.30 | 51.51 | 61.34 | M7 | 17.0 |
| 15 | w040 | 97.58 | 97.54 | 96.33 | -1.25 | 85.29 | 82.92 | 93.70 | 93.94 | 93.56 | M7 | 1.7 |
| 16 | w041 | 91.20 | 94.20 | 93.97 | 2.77 | 74.90 | 81.43 | 98.14 | 98.12 | 98.23 | M7 | 3.0 |
| 17 | w041 | 98.57 | 96.64 | 98.66 | 0.09 | 93.41 | 90.88 | 90.21 | 92.51 | 92.67 | M7 | 4.7 |
| 18 | w041 | 47.72 | 49.30 | 59.85 | 12.13 | 33.19 | 31.44 | 91.87 | 91.92 | 94.20 | M7 | 15.9 |
| 19 | w044 | 97.47 | 98.47 | 97.63 | 0.16 | 84.78 | 84.64 | 89.93 | 93.00 | 93.43 | M7 | 2.2 |
| 20 | w044 | 84.40 | 84.41 | 86.85 | 2.45 | 63.25 | 66.94 | 90.79 | 90.59 | 89.05 | M7 | 4.3 |
| 21 | w044 | 88.53 | 89.57 | 89.46 | 0.93 | 62.26 | 68.85 | 87.46 | 85.89 | 87.94 | M7 | 4.5 |
| 22 | w044 | 99.07 | 98.35 | 99.04 | -0.03 | 93.54 | 95.56 | 93.24 | 93.64 | 93.74 | M7 | 1.7 |
| 23 | w044 | 99.34 | 99.69 | 99.47 | 0.13 | 95.88 | 96.13 | 97.74 | 96.35 | 96.67 | M7 | 1.5 |

## Reproduction

Use the [original inputs](../reading-plan.json) and the [reader comparison instructions](../reading.md#reproduce-the-reader-comparison). After growing each proposal, run the following command and render `out-flow/review.tifxyz` as the second surface. Use the same crop and fixed lookup. We checked the public Python implementation against the coordinate digests of the research runs on all 24 cases. Every grid matched byte for byte.

```sh
python recto/flow/fit.py sheet grown/surface right out-flow --fetch cache
```

[Protocol for additional cases](windows.md) · [Data credits and terms](../../DATA_SOURCES.md)
