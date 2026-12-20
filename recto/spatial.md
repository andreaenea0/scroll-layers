# Spatial transfer on PHerc. 139

**Persistent correction improved 19 of 20 GrowPatch extensions.** The one loss was 1.08 points. The mean score rose from **77.59 to 80.75**. The simpler calibration improved all 20 and averaged **79.96**. Both methods used the same 153,600 approved points and held them fixed. The target masks cover 819,200 positions.

We published the [solver](https://github.com/andreaenea0/scroll-layers/tree/62999b65937f224ac2800589f47b1be9818d03fa/recto) and the [window locations, comparison and primary outcome](https://github.com/andreaenea0/scroll-layers/blob/290efbd3f9b0a7185975a32d79d6db91dd131772/recto/windows.md) before scoring. The windows are disjoint in each winding's mesh coordinates and exclude all windows from both upstream configurations. They share the same four windings as the [44 earlier comparisons](carry.md). This tests new locations on the same scan. Nearby windings may cover neighboring tissue.

## Results

| Method | Mean | Weighted by target count | Within one voxel | Missed or far | Improved vs GrowPatch |
|:---|---:|---:|---:|---:|---:|
| GrowPatch | 77.59 | 77.24 | 34.47% | 13.52% | – |
| GrowPatch + calibration | 79.96 | 79.80 | 41.25% | 11.96% | 20 / 20 |
| **GrowPatch + persistent correction** | 80.75 | 80.87 | 42.35% | 11.59% | 19 / 20 |

The primary outcome gives every window equal weight. The [upstream score](https://github.com/nestorvfx/RectoLocalScrollSolvers/blob/54435f432b755469c4214105037507f667dd18f9/surfnet/eval/score.py) gives full credit within two voxels of normal error for covered points, then tapers to zero at half the winding spacing. The last two percentages are means over windows. “Missed or far” counts uncovered points and those at least half the winding spacing from the registered surface. It fell in 19 windows and tied in one. This fraction alone does not establish a jump between sheets. The fraction within one voxel improved in 13 windows.

| Subgroup | Runs | G | G + calibration | G + persistent | Persistent change vs G |
|:---|---:|---:|---:|---:|---:|
| 7.6 mm | 16 | 77.83 | 80.07 | 80.67 | 2.84 |
| 15.2 mm | 4 | 76.65 | 79.52 | 81.08 | 4.43 |
| Winding 56 | 5 | 76.92 | 79.45 | 80.16 | 3.24 |
| Winding 57 | 5 | 73.17 | 76.03 | 76.23 | 3.06 |
| Winding 58 | 5 | 74.07 | 76.68 | 77.86 | 3.79 |
| Winding 59 | 5 | 86.22 | 87.69 | 88.74 | 2.52 |

Both methods were evaluated separately on every case. The primary method outscored the simpler calibration in 17 windows. No window was dropped and no proposal failed. There are no published SurfNet scores on these new coordinates. For the direct comparison to published methods use the [original benchmark windows](carry.md).

## Each window

| Winding and location | Width | G | G + calibration | G + persistent | Change vs G | Missed or far, G → persistent |
|:---|---:|---:|---:|---:|---:|---:|
| w056 L0 | 320 | 67.78 | 71.32 | 72.23 | +4.45 | 16.55% → 14.58% |
| w056 L1 | 160 | 68.31 | 69.00 | 67.23 | -1.08 | 24.77% → 24.66% |
| w056 L2 | 160 | 70.01 | 73.12 | 73.83 | +3.82 | 15.92% → 12.93% |
| w056 L3 | 160 | 97.04 | 97.91 | 98.31 | +1.27 | 1.07% → 0.78% |
| w056 L4 | 160 | 81.48 | 85.88 | 89.21 | +7.73 | 6.62% → 3.41% |
| w057 L0 | 320 | 71.39 | 73.81 | 74.01 | +2.62 | 17.89% → 16.62% |
| w057 L1 | 160 | 82.78 | 86.24 | 85.17 | +2.39 | 8.57% → 8.04% |
| w057 L2 | 160 | 96.14 | 98.03 | 97.54 | +1.40 | 0.70% → 0.55% |
| w057 L3 | 160 | 68.47 | 72.05 | 73.08 | +4.61 | 14.14% → 10.31% |
| w057 L4 | 160 | 47.05 | 50.02 | 51.35 | +4.30 | 45.88% → 44.58% |
| w058 L0 | 320 | 85.80 | 88.94 | 91.82 | +6.02 | 7.24% → 3.62% |
| w058 L1 | 160 | 88.98 | 91.98 | 93.17 | +4.19 | 4.27% → 2.52% |
| w058 L2 | 160 | 60.05 | 63.07 | 63.46 | +3.41 | 27.03% → 23.75% |
| w058 L3 | 160 | 84.30 | 85.50 | 86.61 | +2.31 | 10.11% → 6.05% |
| w058 L4 | 160 | 51.20 | 53.93 | 54.22 | +3.02 | 33.25% → 30.01% |
| w059 L0 | 320 | 81.62 | 84.02 | 86.24 | +4.62 | 9.00% → 7.35% |
| w059 L1 | 160 | 94.85 | 96.60 | 97.60 | +2.75 | 0.05% → 0.00% |
| w059 L2 | 160 | 97.60 | 98.79 | 98.88 | +1.28 | 0.16% → 0.16% |
| w059 L3 | 160 | 96.21 | 97.68 | 98.68 | +2.47 | 0.41% → 0.25% |
| w059 L4 | 160 | 60.83 | 61.38 | 62.32 | +1.49 | 26.71% → 21.56% |

[All results and coordinate digests](spatial.json) · [Window selection](windows.md) · [Growth, correction and scoring](carry.md#reproduction)

## Four checks in the scan

These examples show the largest gain, the lowest final score, the only regression and the largest gain on a 15.2 mm target. Selection used the scores. Each first row is a full target plus 12 approved columns on the left. The second row shows the central 4.18 mm at five pixels per grid interval. The last row compares the three traces on a native XY slice at the same XYZ location, rounded from the center of the registered target. Blue marks the reference, gold the baseline and green the persistent correction.

### Largest gain · winding 56, location 4

| Registered reference | GrowPatch · 81.48 | Persistent correction · 89.21 |
|:---:|:---:|:---:|
| ![Reference, w056 L4, surface](../evidence/spatial-zone4-surface-0.png) | ![GrowPatch, w056 L4, surface](../evidence/spatial-zone4-surface-1.png) | ![Scroll Layers, w056 L4, surface](../evidence/spatial-zone4-surface-2.png) |
| ![Reference, w056 L4, detail](../evidence/spatial-zone4-detail-0.png) | ![GrowPatch, w056 L4, detail](../evidence/spatial-zone4-detail-1.png) | ![Scroll Layers, w056 L4, detail](../evidence/spatial-zone4-detail-2.png) |
| ![Reference, w056 L4, xy](../evidence/spatial-zone4-xy-0.png) | ![GrowPatch, w056 L4, xy](../evidence/spatial-zone4-xy-1.png) | ![Scroll Layers, w056 L4, xy](../evidence/spatial-zone4-xy-2.png) |

The XY crop is centered at (2535, 4570, 5305). The missed or distant fraction falls from 6.62% to 3.41%.

### Lowest final score · winding 57, location 4

| Registered reference | GrowPatch · 47.05 | Persistent correction · 51.35 |
|:---:|:---:|:---:|
| ![Reference, w057 L4, surface](../evidence/spatial-zone9-surface-0.png) | ![GrowPatch, w057 L4, surface](../evidence/spatial-zone9-surface-1.png) | ![Scroll Layers, w057 L4, surface](../evidence/spatial-zone9-surface-2.png) |
| ![Reference, w057 L4, detail](../evidence/spatial-zone9-detail-0.png) | ![GrowPatch, w057 L4, detail](../evidence/spatial-zone9-detail-1.png) | ![Scroll Layers, w057 L4, detail](../evidence/spatial-zone9-detail-2.png) |
| ![Reference, w057 L4, xy](../evidence/spatial-zone9-xy-0.png) | ![GrowPatch, w057 L4, xy](../evidence/spatial-zone9-xy-1.png) | ![Scroll Layers, w057 L4, xy](../evidence/spatial-zone9-xy-2.png) |

The XY crop is centered at (3463, 1855, 2487). The improved score still leaves 44.58% of the target missed or far from the reference. This proposal needs another trace.

### Only regression · winding 56, location 1

| Registered reference | GrowPatch · 68.31 | Persistent correction · 67.23 |
|:---:|:---:|:---:|
| ![Reference, w056 L1, surface](../evidence/spatial-zone1-surface-0.png) | ![GrowPatch, w056 L1, surface](../evidence/spatial-zone1-surface-1.png) | ![Scroll Layers, w056 L1, surface](../evidence/spatial-zone1-surface-2.png) |
| ![Reference, w056 L1, detail](../evidence/spatial-zone1-detail-0.png) | ![GrowPatch, w056 L1, detail](../evidence/spatial-zone1-detail-1.png) | ![Scroll Layers, w056 L1, detail](../evidence/spatial-zone1-detail-2.png) |
| ![Reference, w056 L1, xy](../evidence/spatial-zone1-xy-0.png) | ![GrowPatch, w056 L1, xy](../evidence/spatial-zone1-xy-1.png) | ![Scroll Layers, w056 L1, xy](../evidence/spatial-zone1-xy-2.png) |

The XY crop is centered at (4624, 3605, 3222). The fraction within one voxel drops from 38.32% to 35.01%. The simpler calibration scores 69.00 on this window.

### Largest gain at 15.2 mm · winding 58, location 0

| Registered reference | GrowPatch · 85.80 | Persistent correction · 91.82 |
|:---:|:---:|:---:|
| ![Reference, w058 L0, surface](../evidence/spatial-zone10-surface-0.png) | ![GrowPatch, w058 L0, surface](../evidence/spatial-zone10-surface-1.png) | ![Scroll Layers, w058 L0, surface](../evidence/spatial-zone10-surface-2.png) |
| ![Reference, w058 L0, detail](../evidence/spatial-zone10-detail-0.png) | ![GrowPatch, w058 L0, detail](../evidence/spatial-zone10-detail-1.png) | ![Scroll Layers, w058 L0, detail](../evidence/spatial-zone10-detail-2.png) |
| ![Reference, w058 L0, xy](../evidence/spatial-zone10-xy-0.png) | ![GrowPatch, w058 L0, xy](../evidence/spatial-zone10-xy-1.png) | ![Scroll Layers, w058 L0, xy](../evidence/spatial-zone10-xy-2.png) |

The XY crop is centered at (3542, 1922, 3459). The fraction missed or far falls from 7.24% to 3.62%.

We used the [surface sampler](../bench/guide_panels.py) and [XY intersection code](../bench/panels.py) with the same CT display window of 36–178. The full view spans grid corners (40, 52) through (211, 211) or (371, 371), at one sample per interval. Central details cover 88 × 88 intervals. The XY crop covers 216 × 128 voxels and is shown at twice the size using nearest-neighbor sampling. These panels show geometry and texture. There are no ink predictions in this comparison.
