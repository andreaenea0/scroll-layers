# Correcting a persistent depth error on PHerc. 139

A new strip can follow the right fold while staying a few voxels too high or too low. This matters when sampling fibers or ink at a fixed depth. We estimate the offset from nearby CT profiles and the last few columns of the approved surface. If two estimates agree on its direction, the correction can persist farther into the extension. We fit only the new strip.

Across **all 44 one-sided tests** in [Mihajlo Nestorović’s public 80-case subset](https://github.com/nestorvfx/RectoLocalScrollSolvers/blob/54435f432b755469c4214105037507f667dd18f9/docs/results/subset80.txt), adding `--carry` to the same GrowPatch proposals improved **41/44** scores. It also scored higher than GF4CmedK in 39/44 cases and higher than GF4Cmedx1TK in 40/44. The two SurfNet variants lead the published methods on this subset by mean and by pooled score respectively. All comparisons use a single fixed method across cases.

| Method | Mean | Location | Pooled | Within one voxel | Missed or far |
|:---|---:|---:|---:|---:|---:|
| G · GrowPatch | 83.62 | 84.30 | 80.94 | 35.96% | 6.05% |
| GF4CmedK | 84.94 | 85.75 | 82.85 | 40.07% | 6.02% |
| GF4Cmedx1TK | 84.59 | 84.93 | 83.62 | 37.95% | 6.50% |
| G + calibrated refit | 87.15 | 87.88 | 82.93 | 43.67% | 4.84% |
| **G + persistent refit** | 89.72 | 90.01 | 86.40 | 46.77% | 4.10% |

The [score](https://github.com/nestorvfx/RectoLocalScrollSolvers/blob/54435f432b755469c4214105037507f667dd18f9/surfnet/eval/score.py) is on a 0–100 scale. A covered target gets full credit within two voxels of the reference in the normal direction, then linearly less down to zero at half the winding spacing. The mean gives each run equal weight. Location first averages within each winding and location pair. Pooled weights runs by target count. The final two columns average fractions by run. “Missed or far” means uncovered or displaced by at least half the winding spacing. It cannot establish a physical layer switch by itself.

The benchmark contains repeated and overlapping targets. The 1,217,600 target coordinates represent **26 distinct square masks at 12 locations on four windings**, including repeats across methods of supplying context. None of the 258,720 approved coordinates changed. The 13 short extensions and sampled profiles from five 160-wide extensions informed development. Earlier benchmark results were known for all cases. In a [separate comparison at 20 new locations](spatial.md) the frozen correction improved 19 of the 20 proposals.

## Measured effects by patch size

| New width and context | Runs | G | GF4CmedK | GF4Cmedx1TK | Calibrated | Persistent | Improved vs G |
|:---|---:|---:|---:|---:|---:|---:|---:|
| 1.9 or 3.8 mm | 13 | 84.60 | 84.46 | 82.25 | 91.36 | 92.09 | 10 |
| 7.6 mm, extension set | 10 | 81.07 | 82.75 | 82.54 | 83.25 | 87.32 | 10 |
| 15.2 mm | 5 | 76.08 | 78.04 | 79.64 | 77.33 | 81.24 | 5 |
| 7.6 mm, varying context | 16 | 86.76 | 88.84 | 89.33 | 89.23 | 91.93 | 16 |
| 28 extensions together | 28 | 81.82 | 82.70 | 81.89 | 85.96 | 88.45 | 25 |

The first calibrated refit fades with distance from the approved edge. The [persistent version](https://github.com/andreaenea0/scroll-layers/blob/62999b65937f224ac2800589f47b1be9818d03fa/recto/calibrate.cjs) combines a strip-wide offset with a local estimate from nearby profiles. This improves the average on the five largest patches. The largest loss against GrowPatch is 2.15 points on a 3.8 mm patch. The worst final score is 62.01. **Review the result in native slices**, especially near breaks where the initial proposal may already be on another sheet.

## Three 15.2 mm examples

Each first row shows a square of approximately 2.3 cm² plus the last 12 approved columns on the left. The next row shows a 4.18 mm detail at the target center. The third row is the XY intersection at that center. All panels use the same raw CT intensity window of 36–178. The outlines show intersections of the reference (blue), GrowPatch (gold) or corrected (green) mesh with the same plane. We use the registered mesh for display and scoring only. These are geometry measurements. No text or ink is inferred.

### Winding 57, location 1

| Registered reference | GrowPatch · 90.42 | Persistent refit · 97.03 |
|:---:|:---:|:---:|
| ![Reference, w057, surface](../evidence/carry-long10-surface-0.png) | ![GrowPatch, w057, surface](../evidence/carry-long10-surface-1.png) | ![Scroll Layers, w057, surface](../evidence/carry-long10-surface-2.png) |
| ![Reference, w057, detail](../evidence/carry-long10-detail-0.png) | ![GrowPatch, w057, detail](../evidence/carry-long10-detail-1.png) | ![Scroll Layers, w057, detail](../evidence/carry-long10-detail-2.png) |
| ![Reference, w057, xy](../evidence/carry-long10-xy-0.png) | ![GrowPatch, w057, xy](../evidence/carry-long10-xy-1.png) | ![Scroll Layers, w057, xy](../evidence/carry-long10-xy-2.png) |

The center of the original proposal cuts through the horizontal fibers. The refit restores much of their continuity. The cross-section passes through (4465, 2549, 4442).

### Winding 58, location 0

| Registered reference | GrowPatch · 73.37 | Persistent refit · 82.75 |
|:---:|:---:|:---:|
| ![Reference, w058, surface](../evidence/carry-long11-surface-0.png) | ![GrowPatch, w058, surface](../evidence/carry-long11-surface-1.png) | ![Scroll Layers, w058, surface](../evidence/carry-long11-surface-2.png) |
| ![Reference, w058, detail](../evidence/carry-long11-detail-0.png) | ![GrowPatch, w058, detail](../evidence/carry-long11-detail-1.png) | ![Scroll Layers, w058, detail](../evidence/carry-long11-detail-2.png) |
| ![Reference, w058, xy](../evidence/carry-long11-xy-0.png) | ![GrowPatch, w058, xy](../evidence/carry-long11-xy-1.png) | ![Scroll Layers, w058, xy](../evidence/carry-long11-xy-2.png) |

In this damaged area on winding 58, compare the light and dark bands across the top right of the overview. At (4164, 4589, 5740), the refit lies closer to the center of the bend. There is still a large error elsewhere.

### Winding 58, location 1

| Registered reference | GrowPatch · 57.82 | Persistent refit · 62.01 |
|:---:|:---:|:---:|
| ![Reference, w058, surface](../evidence/carry-long12-surface-0.png) | ![GrowPatch, w058, surface](../evidence/carry-long12-surface-1.png) | ![Scroll Layers, w058, surface](../evidence/carry-long12-surface-2.png) |
| ![Reference, w058, detail](../evidence/carry-long12-detail-0.png) | ![GrowPatch, w058, detail](../evidence/carry-long12-detail-1.png) | ![Scroll Layers, w058, detail](../evidence/carry-long12-detail-2.png) |
| ![Reference, w058, xy](../evidence/carry-long12-xy-0.png) | ![GrowPatch, w058, xy](../evidence/carry-long12-xy-1.png) | ![Scroll Layers, w058, xy](../evidence/carry-long12-xy-2.png) |

This is the lowest score among the 44 trials. The trace near (2545, 2436, 5776) improves locally, while the extreme error fraction over the patch is still 28.36%. A single good slice cannot validate a whole extension.

All three are from the largest width, chosen to show different outcomes. For each mesh we bilinearly sample the surface over grid corners (40, 52) through (371, 371), then (168, 168) through (256, 256) at five samples per cell. The 216 × 128 voxel native crop passes through the rounded reference coordinates at grid (212, 212). It is shown 2× with nearest-neighbor sampling. See the [earlier small patch and regression](fixtures/README.md) for the initial calibration mode.

## All 44 comparisons

G is GrowPatch. GF4CmedK refines G with SurfNet and retains G where estimates disagree. GF4Cmedx1TK adds another solve. S5 starts SurfNet without GrowPatch. E is the thin plate, RF and RFS are recto local solvers. [Method definitions](https://github.com/nestorvfx/RectoLocalScrollSolvers/blob/54435f432b755469c4214105037507f667dd18f9/docs/SUPPLEMENTARY.md) · [Published scores](https://github.com/nestorvfx/RectoLocalScrollSolvers/blob/54435f432b755469c4214105037507f667dd18f9/docs/results/scores.jsonl) · [Recto scores](https://github.com/nestorvfx/RectoLocalScrollSolvers/blob/54435f432b755469c4214105037507f667dd18f9/docs/results/scores_recto.jsonl)

A mark in the Dev column denotes a case used in development. Changes are in points against GrowPatch. Fractions count uncovered or far targets over the entire new region.

| Case | Dev | G | GF4CmedK | GF4Cmedx1TK | Calibrated | Persistent | Change | Missed or far, G → persistent |
|:---|:---:|---:|---:|---:|---:|---:|---:|---:|
| `0139_w056__03_extend_side_k64_s40__L0` | yes | 95.87 | 83.40 | 76.72 | 97.53 | 97.77 | +1.90 | 0.00% → 0.00% |
| `0139_w056__04_extend_side_k40_s40__L0` | yes | 95.85 | 80.85 | 78.05 | 97.42 | 97.66 | +1.81 | 0.00% → 0.00% |
| `0139_w056__04_extend_side_k40_s40__L1` | yes | 79.58 | 83.42 | 84.37 | 85.98 | 86.30 | +6.72 | 9.25% → 0.00% |
| `0139_w056__05_extend_side_k40_s80__L0` | yes | 84.73 | 87.47 | 86.41 | 90.33 | 92.52 | +7.79 | 5.73% → 0.41% |
| `0139_w056__05_extend_side_k64_s160__L0` | yes | 79.59 | 83.64 | 83.03 | 82.31 | 82.44 | +2.85 | 11.22% → 9.54% |
| `0139_w056__05_extend_side_k64_s160__L1` | – | 84.36 | 84.23 | 84.72 | 85.71 | 85.62 | +1.26 | 5.21% → 4.03% |
| `0139_w056__07_extend_side_k40_s320__L0` | – | 79.09 | 79.07 | 76.56 | 80.15 | 80.13 | +1.04 | 11.95% → 11.83% |
| `0139_w057__04_extend_side_k40_s40__L2` | yes | 80.01 | 91.21 | 89.91 | 91.23 | 91.26 | +11.25 | 1.62% → 0.44% |
| `0139_w057__04_extend_side_k64_s80__L2` | yes | 78.01 | 80.73 | 83.78 | 86.21 | 89.93 | +11.92 | 3.97% → 2.12% |
| `0139_w057__05_extend_side_k64_s160__L0` | yes | 84.85 | 85.02 | 88.42 | 85.21 | 95.20 | +10.35 | 1.89% → 1.00% |
| `0139_w057__07_extend_side_k40_s320__L0` | – | 79.70 | 80.35 | 80.04 | 80.12 | 84.28 | +4.58 | 5.95% → 4.70% |
| `0139_w057__07_extend_side_k40_s320__L1` | – | 90.42 | 93.86 | 96.39 | 93.32 | 97.03 | +6.61 | 2.08% → 1.46% |
| `0139_w058__03_extend_side_k64_s40__L0` | yes | 71.20 | 76.61 | 71.86 | 96.34 | 97.14 | +25.94 | 1.38% → 0.00% |
| `0139_w058__04_extend_side_k40_s40__L0` | yes | 71.02 | 77.84 | 75.65 | 96.14 | 96.89 | +25.87 | 1.56% → 0.00% |
| `0139_w058__04_extend_side_k40_s40__L2` | yes | 97.64 | 92.37 | 84.97 | 97.04 | 96.76 | -0.88 | 0.69% → 0.31% |
| `0139_w058__05_extend_side_k64_s160__L0` | – | 73.38 | 77.13 | 74.28 | 76.83 | 88.29 | +14.91 | 8.14% → 3.77% |
| `0139_w058__05_extend_side_k64_s160__L1` | yes | 84.33 | 84.94 | 85.03 | 85.68 | 88.08 | +3.75 | 9.08% → 6.92% |
| `0139_w058__05_extend_side_k64_s160__L2` | – | 90.02 | 91.92 | 85.80 | 91.44 | 90.20 | +0.18 | 2.29% → 2.69% |
| `0139_w058__06_extend_side_k40_s160__L0` | yes | 73.82 | 76.21 | 74.08 | 77.41 | 88.80 | +14.98 | 7.65% → 3.30% |
| `0139_w058__07_extend_side_k40_s320__L0` | – | 73.37 | 76.50 | 79.25 | 75.05 | 82.75 | +9.38 | 15.23% → 11.79% |
| `0139_w058__07_extend_side_k40_s320__L1` | – | 57.82 | 60.40 | 65.97 | 57.99 | 62.01 | +4.19 | 33.78% → 28.36% |
| `0139_w059__03_extend_side_k64_s40__L1` | yes | 96.78 | 97.12 | 96.28 | 95.86 | 95.11 | -1.67 | 2.00% → 2.06% |
| `0139_w059__04_extend_side_k40_s40__L0` | yes | 88.06 | 84.62 | 74.78 | 91.18 | 89.17 | +1.11 | 0.81% → 0.31% |
| `0139_w059__04_extend_side_k64_s80__L1` | yes | 96.14 | 94.19 | 93.67 | 94.04 | 93.99 | -2.15 | 0.00% → 0.00% |
| `0139_w059__04_extend_side_k64_s80__L2` | yes | 64.89 | 68.16 | 72.76 | 68.32 | 72.69 | +7.80 | 21.37% → 14.41% |
| `0139_w059__05_extend_side_k64_s160__L2` | – | 73.43 | 74.77 | 77.10 | 76.11 | 79.31 | +5.88 | 13.45% → 9.03% |
| `0139_w059__06_extend_side_k40_s160__L1` | yes | 94.01 | 94.64 | 94.67 | 95.90 | 96.14 | +2.13 | 0.24% → 0.20% |
| `0139_w059__06_extend_side_k40_s160__L2` | – | 72.88 | 75.04 | 78.24 | 75.92 | 79.16 | +6.28 | 13.76% → 9.53% |
| `0139_w056__09_context_side_k10_s160__L1` | – | 84.88 | 85.21 | 85.35 | 86.08 | 85.86 | +0.98 | 5.02% → 3.81% |
| `0139_w056__10_context_side_k20_s160__L0` | – | 82.20 | 84.22 | 83.53 | 84.65 | 84.74 | +2.54 | 9.44% → 8.18% |
| `0139_w056__10_context_side_k20_s160__L2` | – | 93.70 | 96.11 | 94.80 | 96.99 | 97.64 | +3.94 | 0.46% → 0.45% |
| `0139_w057__08_context_side_k5_s160__L1` | – | 89.65 | 97.42 | 97.62 | 95.06 | 98.66 | +9.01 | 1.10% → 0.31% |
| `0139_w057__10_context_side_k20_s160__L0` | – | 83.91 | 87.46 | 92.49 | 84.45 | 94.83 | +10.92 | 2.20% → 1.11% |
| `0139_w057__10_context_side_k20_s160__L1` | – | 89.30 | 94.58 | 97.00 | 94.46 | 98.09 | +8.79 | 1.59% → 0.91% |
| `0139_w057__11_context_side_k80_s160__L1` | – | 89.74 | 93.60 | 97.27 | 95.00 | 98.59 | +8.85 | 1.21% → 0.43% |
| `0139_w058__08_context_side_k5_s160__L1` | – | 81.87 | 82.34 | 84.82 | 83.20 | 86.08 | +4.21 | 11.69% → 7.54% |
| `0139_w058__09_context_side_k10_s160__L1` | – | 82.21 | 83.02 | 86.08 | 83.71 | 86.52 | +4.31 | 11.29% → 7.21% |
| `0139_w058__10_context_side_k20_s160__L0` | – | 73.43 | 76.42 | 75.90 | 76.99 | 88.64 | +15.21 | 7.84% → 3.34% |
| `0139_w058__10_context_side_k20_s160__L1` | – | 83.41 | 83.72 | 83.62 | 84.93 | 87.52 | +4.11 | 9.92% → 7.18% |
| `0139_w058__10_context_side_k20_s160__L2` | – | 90.34 | 91.38 | 89.15 | 91.59 | 90.52 | +0.18 | 2.24% → 2.60% |
| `0139_w058__11_context_side_k80_s160__L1` | – | 83.31 | 84.25 | 84.53 | 84.86 | 87.50 | +4.19 | 10.03% → 7.20% |
| `0139_w059__08_context_side_k5_s160__L1` | – | 93.16 | 93.74 | 91.26 | 94.86 | 94.64 | +1.48 | 0.97% → 0.95% |
| `0139_w059__09_context_side_k10_s160__L1` | – | 93.06 | 93.53 | 92.04 | 94.96 | 94.95 | +1.89 | 0.86% → 0.86% |
| `0139_w059__11_context_side_k80_s160__L1` | – | 94.06 | 94.47 | 93.75 | 95.87 | 96.06 | +2.00 | 0.12% → 0.09% |

## Reproduction

Use the [frozen code](https://github.com/andreaenea0/scroll-layers/tree/62999b65937f224ac2800589f47b1be9818d03fa/recto) and the [same public CT, model, GrowPatch binary and evaluation protocol](refit.md#reproduce-one-trial-or-the-full-set). Keep the approved surface and the fine-grid GrowPatch output unchanged. Substitute the following for the last two commands.

```sh
node "$LAYERS/recto/refit.cjs" 139 inputs/sheet grown/surface right "$N" \
  persistent --fetch ct-cache --carry
python benchmark/score_surface.py --case "$CASE" --device cpu \
  grown/surface persistent/refined.tifxyz
```

All 44 recomputed GrowPatch scores match their published counterparts at four decimal places on the 0–1 scale. Seven of the missed-or-far fractions differ by 0.0001. The aggregate baseline tables use the published values. The [machine-readable file](carry.json) includes our GrowPatch reruns, the two published SurfNet comparisons, the two CT corrections and float32 XYZ digests of the persistent correction. The per-case table shows the recomputed GrowPatch results. All corrected grids have exactly the requested mask and preserve the original float32 coordinates on the approved band.

[Review your own VC3D edge](native.md) · [Data credits and licenses](../DATA_SOURCES.md)
