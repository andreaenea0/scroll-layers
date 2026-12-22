# Extra CT context on PHerc. 172

[Fixed follow-up](https://github.com/andreaenea0/scroll-layers/blob/eb529e4c6eb09e18f1e8fdf05e249d158409f745/recto/winding/ink-line172-results.md#interlaced-follow-up) · [Measurements](line-lattice.json) · [Reference, versions and attribution](ink-line172.md)

The second grid improves both full-strip comparisons on the 4,800-pixel strip. The weakest third is still the right. At 534 crops three targets pass. At [910 crops](#result-at-910-cubes) all four pass.

## Results on all 3,768,000 positions

All methods below use Reader V3 on the same 2024 CT reconstruction. Values are Pearson correlations with public TimeSformer maps after smoothing with σ 4 pixels. The two targets from the [ink3d comparison](https://github.com/yuichi916/vesuvius-ink3d/blob/770107e72c785aa202f92a31e0ed4d9a7c7f85fc/RESULTS.md#pherc0172--a-line-of-text-from-ct-crops-alone) are >0.783 and >0.772 for mean and max respectively.

| Method | Cubes | July mean ±3 | July max ±2 | November mean ±3 | November max ±2 |
|---|---:|---:|---:|---:|---:|
| Original | 282 | 0.79832 | 0.78841 | 0.70800 | 0.69663 |
| Direction | 282 | 0.83456 | 0.83123 | 0.76320 | 0.75983 |
| Direction + second grid | 534 | 0.84773 | 0.84359 | 0.77785 | 0.77435 |
| Direction + two more partial grids | 910 | 0.85438 | 0.84960 | 0.78508 | 0.78172 |

At 534 crops on the November map, left, middle and right mean ±3 correlations are 0.81914, 0.77562 and 0.74540. After subtracting a σ 40 px background, the full-strip result is 0.58066 (from 0.55804). Excluding pixels black on either reference changes the November mean to 0.77850. The 534 crops cost 8,782 reader calls. Same CT-only direction rule, offsets and tent weights. [Reproduction commands](ink-line172-results.md#interlaced-follow-up).

The external report uses 158 fewer positions. It does not specify the exact reference and mask. Image correlation can reward shared background and artifacts. We are measuring agreement with published scores. This strip cannot establish new text or a win on independent ink labels.

## Budget test fixed before the next inference

Keep the first 534 crops and add exactly 376. Place two new stride-192 grids with offsets (48,144,48) and (144,48,144) in ZYX. From each take 188 cubes with the largest sum of geometric tent weights over unshifted evaluation positions. The selection uses the mesh for scheduling. The reader receives only raw CT. No new direction rule, calibration, registration or reference selection. This is a further development test on the same 2024 strip.

This gives the same count of 910 crops reported for ink3d. The layouts and costs per crop can differ. The plan has 245,436,058 crop samples over 26,376,000 depth queries. Compare the same four thresholds on full support. Keep the 534-crop cache in place.

```sh
python3 -m recto.winding.line_budget line --scan 0 --plan
python3 -m recto.winding.line_budget line --scan 0 --fetch --weights reader-v3.pth
python3 -m recto.winding.line_budget line --scan 0 --score
```

## Result at 910 cubes

**Four of four numerical targets passed.** The [fixed 910-crop extension](https://github.com/andreaenea0/scroll-layers/blob/4fef11bbc1204a41c5ae26c01c4f4d95273fbeca/recto/winding/line-lattice.md#budget-test-fixed-before-the-next-inference) used 15,676 Reader V3 calls. All 26,376,000 requested depths were covered. No pixels were dropped for the main result. [Full measurements and tile digest](line-910.json).

| Published map on 20241024131838 | Mean ±3, target >0.783 | Max ±2, target >0.772 |
|---|---:|---:|
| July | 0.85438 | 0.84960 |
| November | **0.78508** | **0.78172** |

The smaller November margin is **0.00208**. The first 480 columns, including ring artifacts, are in the calculation. On that reference the mean ±3 correlations by third are 0.82476, 0.78297 and 0.75515, compared with 0.81914, 0.77562 and 0.74540 at 534 cubes. After subtracting a σ 40 px background, the full mean ±3 result rises from 0.58066 to 0.59365. When both reference maps must be nonblack and the smoothing is recomputed, 3,762,500 positions remain, with 0.78575 for mean ±3 and 0.78227 for max ±2.

This test uses the same published footprint and count of 256³ CT crops as [ViewsEngineer's ink3d result](https://github.com/yuichi916/vesuvius-ink3d/blob/770107e72c785aa202f92a31e0ed4d9a7c7f85fc/RESULTS.md#pherc0172--a-line-of-text-from-ct-crops-alone). Their exact mask, CT reconstruction, TimeSformer version and sampling details are not fully specified. The number of crops does not fix the compute budget. Our crop selection and final evaluation use the published mesh. Only the predictor itself is blind to geometry. Reader V3 has seen other segments of PHerc. 172. Our result is on one development strip and does not apply to the [2026 reconstruction](ink-line172-results.md). Agreement with a prediction cannot establish letter accuracy or superiority on independent labels.

### Sensitivity to the 158-position difference

The two evaluations differ by 158 positions in their **counts**. If the external mask were a subset of ours and the only operation were to exclude those pairs *after* filtering, **no choice of 158 positions can erase either November margin**. We checked the following conservative lower bounds on Pearson correlation, recomputing the means and variances after any such removal.

| Reference | Mean ±3, lower bound | Max ±2, lower bound |
|---|---:|---:|
| July | 0.85433 | 0.84955 |
| November | 0.78501 | 0.78165 |

The bounds are rounded down. They do not address shifting the sample grid, choosing another reconstruction or map, substituting pixels or changing the weights used in smoothing.

**Calculation.** Standardize both series over the full N pairs to unit population variance and zero mean. Write r for their correlation. Sum the m largest values of (x + y)² / 4 and divide by N − m to get h. The bound is (r − h) / (1 − h) when r > h.

To see why, put u = (x + y) / 2 and v = (x − y) / 2. On the retained set denote the sums of squared, re-centered u and v by U and V. Removing up to m pairs reduces the original sum of squares of u by at most Nh. This includes the cost of re-centering, bounded by Cauchy–Schwarz applied to the removed u values. V can only decrease. The retained cross product is U − V, and the geometric mean of the sums of squares of x and y is at most their arithmetic mean U + V. Since U − V remains positive, the correlation is at least (U − V) / (U + V). This ratio increases with U and decreases with V. Substitute the original values N(1 + r)/2 and N(1 − r)/2, reducing only the first by Nh, to obtain the bound.

[Code](line_mask.py) · [Unrounded numbers](line-mask.json). The test enumerates 16,728 small examples of deletion sets and checks the lower bounds against re-calculated correlations.

```sh
python3 -m recto.winding.line_mask test
python3 -m recto.winding.line_mask line
```

[Planner and runner](line_budget.py). Credit to the tracers, Angelotti et al., the Vesuvius Challenge teams, the TimeSformer contributors, Domenico Russo, ViewsEngineer and EconLearn. Numerical measurements CC BY-NC 4.0, original code MIT.
