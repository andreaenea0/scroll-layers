# Predicting three windings from two boundaries

[Run it](README.md) · [Plan and solver before the test](https://github.com/andreaenea0/scroll-layers/tree/9dc4f2f1a548ab5436f2b5a527818ee99c3b4c02/recto/stack) · [Six paired CT views](panels.md) · [All measured counts](scores.json) · [Two separate single-gap checks](checks.md)

**Scroll Layers recovered more of the middle surface in seven of seven tests than two successive VC3D neighbor steps from either side.** With both boundaries available to both methods, it beat an independent local M7 search in six of seven. Most vertices remain outside the two-voxel tolerance. The predictions can be used as editable starting points.

## PHerc. 1447 transfer test

Only w058, w062 and M7 entered the three-sheet prediction. The middle output, fixed in advance, covered **28,490 of 75,181** reference vertices on w060 within two voxels (17.28 µm). A local M7 search covered 26,649. The two directions of VC3D reached 15,350 and 13,947. The matched reference area estimate was **8.71 cm²** for Scroll Layers, 8.15 for local M7, 4.68 for VC3D out and 4.20 for VC3D in. This entire reference is already public.

| Method | Recall 2 | Precision 2 | F1 | Recall 4 | Area 2 |
|---|---:|---:|---:|---:|---:|
| Even spacing | 31.08 | 34.18 | 32.56 | 54.53 | 32.10 |
| Local M7 | 35.45 | 36.73 | 36.08 | 56.79 | 36.31 |
| VC3D out | 20.42 | 21.13 | 20.77 | 40.35 | 20.86 |
| VC3D in | 18.55 | 17.67 | 18.10 | 34.44 | 18.72 |
| Scroll Layers | 37.90 | 41.75 | 39.73 | 57.72 | 38.82 |

The reference was withheld from the fit. We knew this mesh from earlier work, including the separate [single-gap experiments](checks.md) where w060 is an input. Neither of the other two predicted ranks here has a numbered reference in this comparison. We make no claim of discovering two new sheets.

## PHerc. 139

### Six middle windings, equally weighted

The 706,252 reference vertices come from w025, w033, w036, w042, w053 and w057. The tolerance is 18.724 µm.

| Method | Recall 2 | Precision 2 | F1 | Recall 4 | Area 2 |
|---|---:|---:|---:|---:|---:|
| Even spacing | 15.58 | 18.12 | 16.59 | 30.08 | 15.83 |
| Local M7 | 32.47 | 40.35 | 35.66 | 46.13 | 33.49 |
| VC3D out | 17.62 | 16.86 | 17.19 | 33.42 | 17.94 |
| VC3D in | 22.51 | 23.25 | 22.65 | 40.13 | 22.90 |
| Scroll Layers | 38.34 | 47.14 | 41.95 | 53.05 | 39.67 |

### All 18 targets, equally weighted

These include the same six middle windings. There are 2,118,898 reference vertices. Summing counts across targets gives 864,332 hits for Scroll Layers and 772,108 for local M7. The table gives equal weight to small and large targets.

| Method | Recall 2 | Precision 2 | F1 | Recall 4 | Area 2 |
|---|---:|---:|---:|---:|---:|
| Even spacing | 17.83 | 20.63 | 18.91 | 33.61 | 18.19 |
| Local M7 | 35.62 | 44.06 | 38.95 | 50.76 | 37.02 |
| VC3D out | 19.79 | 18.85 | 19.20 | 36.89 | 20.20 |
| VC3D in | 22.66 | 23.63 | 22.87 | 39.99 | 23.11 |
| Scroll Layers | 39.53 | 49.11 | 43.33 | 54.85 | 41.12 |

Scroll Layers beat local M7 at 14 of 18 ranks. It lost on w037 and all three ranks between 40 and 44. VC3D led all methods on w032 from the inside and lost narrowly to local M7 on w037 from the outside. These cases are correlated and have overlapping inputs. The poor performance between w040 and w044 coincides with particularly weak evidence for the assumed count.

## Every target on PHerc. 139

Percent of the complete reference within two voxels. Bold marks the largest value in each row.

| Flanks | Target | Vertices | Even | Local M7 | VC3D out | VC3D in | Scroll Layers |
|---|---|---:|---:|---:|---:|---:|---:|
| 23–27 | 24 | 92,317 | 19.61 | 52.22 | 29.73 | 22.37 | **55.45** |
| 23–27 | 25 | 97,807 | 12.78 | 38.39 | 21.24 | 27.90 | **49.01** |
| 23–27 | 26 | 111,436 | 14.23 | 33.93 | 16.46 | 35.13 | **45.35** |
| 31–35 | 32 | 110,535 | 11.80 | 26.69 | **30.96** | 6.87 | 27.77 |
| 31–35 | 33 | 112,113 | 9.74 | 17.20 | 20.27 | 8.01 | **20.99** |
| 31–35 | 34 | 111,701 | 9.55 | 19.06 | 16.21 | 11.65 | **22.45** |
| 34–38 | 35 | 60,865 | 17.03 | 27.46 | 19.72 | 20.85 | **34.60** |
| 34–38 | 36 | 84,160 | 15.70 | 25.98 | 11.32 | 27.08 | **30.65** |
| 34–38 | 37 | 89,514 | 21.80 | **36.71** | 9.71 | 35.35 | 34.29 |
| 40–44 | 41 | 103,619 | 15.58 | **36.77** | 25.28 | 7.38 | 29.32 |
| 40–44 | 42 | 99,050 | 13.99 | **34.97** | 9.07 | 25.33 | 32.64 |
| 40–44 | 43 | 104,559 | 22.05 | **43.94** | 9.22 | 33.84 | 38.21 |
| 51–55 | 52 | 159,516 | 26.10 | 50.82 | 35.87 | 16.91 | **56.29** |
| 51–55 | 53 | 158,195 | 20.84 | 43.35 | 24.26 | 21.69 | **50.30** |
| 51–55 | 54 | 170,876 | 21.91 | 34.89 | 14.87 | 29.57 | **38.87** |
| 55–59 | 56 | 145,447 | 23.04 | 40.20 | 26.73 | 18.45 | **47.34** |
| 55–59 | 57 | 154,927 | 20.42 | 34.94 | 19.53 | 25.08 | **46.45** |
| 55–59 | 58 | 152,261 | 24.83 | 43.65 | 15.76 | 34.44 | **51.57** |

## Evidence for the assumed count

The requested three layers were imposed in **all** intervals, including all three warnings. The fourth column measures the fraction of active rays with three or more separated M7 peaks. The last column counts profiles where the initial depth estimates came too close and triggered a joint search. The estimates can collide even when peaks are present.

| Scroll | Flanks | Active rays | At least three peaks | Below half | Collisions |
|---|---|---:|---:|---|---:|
| 139 | 23–27 | 82,164 | 77.35% | No | 7,988 |
| 139 | 31–35 | 58,744 | 38.37% | **Yes** | 25,752 |
| 139 | 34–38 | 86,805 | 36.77% | **Yes** | 41,733 |
| 139 | 40–44 | 96,948 | 24.71% | **Yes** | 41,049 |
| 139 | 51–55 | 145,638 | 55.84% | No | 44,913 |
| 139 | 55–59 | 142,823 | 63.66% | No | 33,661 |
| 1447 | 58–62 | 69,064 | 58.57% | No | 17,152 |

## How to read the measurements

- All table metrics are percentages. Recall 2 counts every valid reference vertex within two native voxels of a predicted triangle. Precision reverses the query. F1 combines those two numbers on each surface before averaging. Recall 4 doubles the tolerance. Area 2 uses one area-weighted sample at each reference triangle centroid.
- Prediction, equal spacing and local M7 use the same two flanks. VC3D uses one flank, applying `gen_neighbor` successively to its own outputs. The method benefits from the second boundary. All five methods completed on all targets.
- No target-dependent selection, rigid alignment or cropping. A match can still be on the wrong side of a fold. Data from one scroll and neighboring rays are highly correlated. These are geometric comparisons against existing meshes, with no ink or legibility labels.
- [Scores](scores.json) include per-direction counts, triangle areas, coordinate hashes, peak histograms and collisions. The numerical summaries are derived from [Vesuvius Challenge data](../../DATA_SOURCES.md) under CC BY-NC 4.0.
