# Profile flow on 36 additional PHerc. 139 regions

**Flow reduced the most severe errors, with a cost in close alignment.** On the 30 spatially selected cases, the mean tapered score rose from **71.99 to 73.88**. The fraction missed or farther than half a winding spacing fell from **19.43% to 15.28%**. But 10,992 fewer coordinates matched the reference within two voxels. Use this fit to inspect a possible drift. Preserve the original trace.

We [published the solver, inputs and protocol](https://github.com/andreaenea0/scroll-layers/tree/1b7018af9cffbac7b64109e7f5cab497a40344f4/recto/flow) before growing these extensions. All 36 are included. Each method used the same GrowPatch proposal in each window. No settings changed. The 36 masks matched the intended areas and all 172,800 approved points were preserved. The data are new locations on the same scan and windings as the [development study](development.md).

## Primary outcome on 30 spatially selected extensions

Each extension has a 120 × 120 target. Each window has equal weight. The benchmark gives full credit up to two voxels from the reference and tapers to zero at half the nominal winding spacing. Missed sites earn zero. G denotes GrowPatch, Carry denotes the [persistent CT correction](../carry.md), and Flow denotes [anchored profile flow](README.md). Changes are relative to G. All columns except the counts use a scale of 0–100.

| Method | Score | Better / worse | Within one | Within two | Missed or far | Covered |
|:---|---:|---:|---:|---:|---:|---:|
| G | 71.99 | – | 39.09 | 57.18 | 19.43 | 94.80 |
| G + Carry | 72.65 | 20 / 10 | 34.08 | 56.12 | 18.20 | 94.60 |
| G + Flow | **73.88** | 19 / 11 | 34.79 | 54.64 | **15.28** | 96.41 |

Of the 432,000 target positions, G matched 247,037 within two voxels, Carry matched 242,427 and Flow matched 236,045. Flow won 15 and lost 15 cases by this stricter measure. The missed-or-far rate improved on 11, tied on two and increased on 17. A few recoveries account for the overall reduction.

| Winding | G score | Flow score | Score wins / 6 | G within two | Flow within two |
|:---|---:|---:|---:|---:|---:|
| w035 | 56.08 | 65.44 | 5 | 34.26% | 37.45% |
| w039 | 78.89 | 78.57 | 3 | 60.23% | 55.98% |
| w040 | 88.33 | 88.50 | 3 | 75.07% | 71.43% |
| w041 | 65.80 | 67.64 | 4 | 54.47% | 53.16% |
| w044 | 70.87 | 69.22 | 4 | 61.90% | 55.17% |

**Sensitivity to location.** The largest gain was +39.92 points on case 11, the only raw CT fallback in this group. Removing it leaves an average gain of 0.57. Removing all six w035 cases leaves **75.97 vs 75.98**. The reference meshes and the spatially related samples limit how much these differences say about a new roll.

## Secondary outcome on six additional annotated areas

The [six separate w040 cases](windows.md) had 333,056 supervised pixels, including 184,743 marked as ink. We rendered both proposals and the original using the same VC3D build and sampled the same fixed Reader V4 at the same lookup indices in each crop.

| Method | Mean AP | Mean AUROC | Score | Within one | Within two | Missed or far |
|:---|---:|---:|---:|---:|---:|---:|
| G | 77.33 | 74.00 | 82.45 | 50.78% | 72.05% | 13.22% |
| G + Carry | 76.29 | 73.13 | 80.06 | 36.84% | 61.48% | 13.56% |
| G + Flow | 80.11 | 75.46 | 83.05 | 44.18% | 66.70% | 8.99% |

Average precision (AP) rose in two cases and fell in four with Flow. Case 0 contributed +18.73 points. Without it AP fell from 82.48 to 82.07. That case has the worst correspondence to the reference, with median lookup distance 23.19 voxels and a 90th percentile of 59.75. Its surface also has local distortions, visible below. We keep it in the declared comparison. There is no basis here for claiming a general improvement in ink detection or a new reading. The frozen reader may have seen these labels during its original training.

## Direct CT comparisons

The first row samples the scan on each mesh. The second row overlays the mesh on the same XY slice. The cyan line is the registered reference, amber the input and green the flow result. All use [the development display settings](development.md#other-recoveries-and-a-regression). The headings identify why each example is shown. These views check a single section of each 5.7 mm target.

### Largest spatial gain, w035 case 11

| Registered reference | GrowPatch · 16.28 | Profile flow · 56.20 |
|:---:|:---:|:---:|
| ![Registered reference surface](../../evidence/test11-surface-0.png) | ![GrowPatch surface](../../evidence/test11-surface-1.png) | ![Profile flow surface](../../evidence/test11-surface-2.png) |
| ![Registered reference at Z 3533](../../evidence/test11-xy-0.png) | ![GrowPatch at Z 3533](../../evidence/test11-xy-1.png) | ![Profile flow at Z 3533](../../evidence/test11-xy-2.png) |

The original crosses a dark gap near the middle of the XY image. The correction recovers some of the horizontal fibers. Much of the center remains missing. The two-voxel count rises from 655 to 4,365.

### Largest spatial loss, w035 case 9

| Registered reference | GrowPatch · 84.60 | Profile flow · 60.91 |
|:---:|:---:|:---:|
| ![Registered reference surface](../../evidence/test9-surface-0.png) | ![GrowPatch surface](../../evidence/test9-surface-1.png) | ![Profile flow surface](../../evidence/test9-surface-2.png) |
| ![Registered reference at Z 5820](../../evidence/test9-xy-0.png) | ![GrowPatch at Z 5820](../../evidence/test9-xy-1.png) | ![Profile flow at Z 5820](../../evidence/test9-xy-2.png) |

The center slice looks close, yet the upper right loses texture and the two-voxel count across the full window falls from 8,157 to 4,784. A central section alone can miss an error elsewhere.

### Lowest spatial score after correction, w041 case 28

| Registered reference | GrowPatch · 12.48 | Profile flow · 13.22 |
|:---:|:---:|:---:|
| ![Registered reference surface](../../evidence/test28-surface-0.png) | ![GrowPatch surface](../../evidence/test28-surface-1.png) | ![Profile flow surface](../../evidence/test28-surface-2.png) |
| ![Registered reference at Z 3540](../../evidence/test28-xy-0.png) | ![GrowPatch at Z 3540](../../evidence/test28-xy-1.png) | ![Profile flow at Z 3540](../../evidence/test28-xy-2.png) |

Both proposals follow a different band from the reference. The second render contains visible fibers even when the geometric score is 13.22. Only 533 of 14,400 sites agree within two voxels after correction. The solver can follow a plausible neighboring layer.

### Largest AP gain, w040 case 0

| Registered reference | GrowPatch · 27.54 | Profile flow · 40.29 |
|:---:|:---:|:---:|
| ![Registered reference surface](../../evidence/test0-surface-0.png) | ![GrowPatch surface](../../evidence/test0-surface-1.png) | ![Profile flow surface](../../evidence/test0-surface-2.png) |
| ![Registered reference at Z 7906](../../evidence/test0-xy-0.png) | ![GrowPatch at Z 7906](../../evidence/test0-xy-1.png) | ![Profile flow at Z 7906](../../evidence/test0-xy-2.png) |

The central line gets closer, yet the lower portion of the rendering is distorted. There are **245 nonpositive triangle area-vector dot products** between the proposed and corrected grids. Each flags a degenerate triangle or a change of orientation of at least 90 degrees. AP rises from 51.59 to 70.31. **Do not accept this patch automatically.** No other test case tripped this diagnostic. The ±32 voxel profile support was exceeded at 4,090 sites in case 0 and 84 sites in case 24.

## Per-window results

The [machine-readable results](results.json) include the complete input and output coordinate digests, counts, coverage and paired reader metrics. Δ G is the change in geometric score from G to Flow. The ≤2 columns are percentages of all target grid positions. Max Δ is the largest absolute normal displacement in voxels. [Reproduction steps](windows.md#reproduce-the-input-strips) and [input manifest](windows.json).

### Spatial cases

| ID | Winding | G | Carry | Flow | Δ G | G ≤2 | Flow ≤2 | Signal | Max Δ (vx) |
| ---: | :--- | ---: | ---: | ---: | ---: | ---: | ---: | :--- | ---: |
| 6 | w035 | 50.54 | 57.67 | 75.75 | 25.21 | 23.01 | 47.64 | M7 | 14.5 |
| 7 | w035 | 40.57 | 38.60 | 53.49 | 12.92 | 23.21 | 26.33 | M7 | 23.1 |
| 8 | w035 | 66.56 | 69.06 | 67.90 | 1.34 | 38.24 | 41.83 | M7 | 25.4 |
| 9 | w035 | 84.60 | 84.15 | 60.91 | -23.69 | 56.65 | 33.22 | M7 | 15.8 |
| 10 | w035 | 77.90 | 79.85 | 78.42 | 0.52 | 59.92 | 45.38 | M7 | 7.0 |
| 11 | w035 | 16.28 | 17.71 | 56.20 | 39.92 | 4.55 | 30.31 | raw CT | 28.1 |
| 12 | w039 | 92.77 | 93.91 | 92.91 | 0.14 | 72.72 | 73.70 | M7 | 4.2 |
| 13 | w039 | 56.00 | 56.41 | 52.63 | -3.37 | 36.31 | 28.60 | M7 | 25.7 |
| 14 | w039 | 95.21 | 97.48 | 96.54 | 1.33 | 74.13 | 80.19 | M7 | 1.8 |
| 15 | w039 | 95.86 | 97.27 | 94.42 | -1.44 | 86.56 | 73.06 | M7 | 4.2 |
| 16 | w039 | 77.12 | 75.42 | 79.05 | 1.93 | 56.33 | 53.30 | M7 | 14.2 |
| 17 | w039 | 56.41 | 51.00 | 55.89 | -0.52 | 35.30 | 27.01 | M7 | 31.9 |
| 18 | w040 | 81.11 | 79.57 | 82.58 | 1.47 | 61.20 | 62.57 | M7 | 10.8 |
| 19 | w040 | 97.35 | 95.17 | 95.37 | -1.98 | 89.62 | 84.04 | M7 | 3.1 |
| 20 | w040 | 93.26 | 94.82 | 87.18 | -6.08 | 77.09 | 57.47 | M7 | 7.5 |
| 21 | w040 | 93.71 | 90.34 | 93.39 | -0.32 | 86.83 | 83.84 | M7 | 2.8 |
| 22 | w040 | 79.10 | 79.72 | 80.59 | 1.49 | 67.15 | 65.70 | M7 | 5.1 |
| 23 | w040 | 85.47 | 86.77 | 91.89 | 6.42 | 68.53 | 74.99 | M7 | 13.5 |
| 24 | w041 | 38.01 | 42.65 | 51.68 | 13.67 | 27.56 | 22.22 | M7 | 41.5 |
| 25 | w041 | 93.69 | 88.48 | 89.15 | -4.54 | 76.33 | 71.46 | M7 | 10.0 |
| 26 | w041 | 97.99 | 98.06 | 99.16 | 1.17 | 93.24 | 94.89 | M7 | 4.0 |
| 27 | w041 | 99.48 | 99.12 | 99.93 | 0.45 | 97.24 | 99.27 | M7 | 2.0 |
| 28 | w041 | 12.48 | 22.95 | 13.22 | 0.74 | 3.60 | 3.70 | M7 | 13.6 |
| 29 | w041 | 53.13 | 54.13 | 52.71 | -0.42 | 28.86 | 27.44 | M7 | 22.2 |
| 30 | w044 | 60.60 | 62.85 | 65.54 | 4.94 | 48.67 | 53.67 | M7 | 23.9 |
| 31 | w044 | 18.61 | 19.13 | 23.16 | 4.55 | 9.13 | 13.28 | M7 | 10.6 |
| 32 | w044 | 97.51 | 98.38 | 89.96 | -7.55 | 90.02 | 62.45 | M7 | 4.7 |
| 33 | w044 | 51.97 | 52.21 | 39.67 | -12.30 | 38.07 | 14.69 | M7 | 8.6 |
| 34 | w044 | 99.72 | 99.61 | 99.74 | 0.02 | 97.69 | 98.18 | M7 | 2.2 |
| 35 | w044 | 96.79 | 96.95 | 97.26 | 0.47 | 87.81 | 88.76 | M7 | 3.5 |

### Annotated cases

| ID | Winding | G | Carry | Flow | Δ G | G ≤2 | Flow ≤2 | G AP | Carry AP | Flow AP | Signal | Max Δ (vx) |
| ---: | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- | ---: |
| 0 | w040 | 27.54 | 21.56 | 40.29 | 12.75 | 18.32 | 21.02 | 51.59 | 49.36 | 70.31 | M7 | 43.7 |
| 1 | w040 | 96.12 | 92.81 | 96.47 | 0.35 | 85.09 | 83.79 | 90.39 | 90.14 | 88.01 | M7 | 4.4 |
| 2 | w040 | 97.10 | 94.88 | 96.42 | -0.68 | 86.72 | 84.55 | 71.13 | 70.47 | 70.90 | M7 | 3.3 |
| 3 | w040 | 89.57 | 88.02 | 85.91 | -3.66 | 82.27 | 73.64 | 75.65 | 76.48 | 75.14 | M7 | 5.6 |
| 4 | w040 | 93.19 | 93.93 | 91.64 | -1.55 | 80.98 | 74.51 | 87.36 | 83.04 | 85.06 | M7 | 6.7 |
| 5 | w040 | 91.18 | 89.17 | 87.59 | -3.59 | 78.90 | 62.71 | 87.84 | 88.26 | 91.25 | M7 | 15.9 |

[Solver](README.md) · [Data credits](../../DATA_SOURCES.md)
