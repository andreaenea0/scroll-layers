# Independent CPU replay on 24 starts

The three alternative columns come from native CT inference using [the comparison adapter](../comparisons/README.md). Scroll Layers uses the same IDs from the default run. The main table in the README uses the published scores. This is the small visual audit sample of three named starts and three per scroll chosen by hash. All 24 belong to the 439. Treat intervals on this subset as descriptive only.

Each of the 7 scrolls has equal weight. Coverage includes every start, even when tracing stops. Reverse precision averages the matched fractions on starts with predicted faces. The distant rate pools all predicted faces across scrolls.

| Method | Coverage | Reverse precision | Usable starts | Distant faces | Distant rate | Folded faces |
|---|---:|---:|---:|---:|---:|---:|
| scroll-layers | 62.03% | 90.39% | 22/24 | 78/2627 | 2.969% | 0 |
| villa | 34.76% | — | 12/24 | 9/1431 | 0.629% | 0 |
| refit | 39.03% | 97.83% | 18/24 | 15/1519 | 0.987% | 0 |
| accepted | 50.77% | 90.89% | 22/24 | 65/2011 | 3.232% | 0 |

## Coverage difference in percentage points · scroll-layers minus each alternative

Paired 95% intervals use 10,000 bootstrap draws within scrolls and seed 151215. Spatial draws resample 23 occupied 1,024-voxel cubes, keeping starts in each cube together. Precision columns use only starts where both methods returned faces. A dash indicates an undefined rate.

| Alternative | Difference | By start | By block | Lowest scroll difference | Shared starts | scroll-layers precision | Alternative precision |
|---|---:|---:|---:|---:|---:|---:|---:|
| villa | +27.26 | [+14.50, +40.27] | [+14.94, +40.40] | -4.64 | 12 | — | — |
| refit | +23.00 | [+11.27, +34.78] | [+11.70, +34.29] | +3.08 | 17 | 93.54% | 97.83% |
| accepted | +11.26 | [+1.47, +20.83] | [+1.51, +20.96] | -13.02 | 20 | 86.93% | 90.84% |

## Coverage by scroll

| Method | PHerc0125 | PHerc0800 | PHerc0826 | PHerc1203 | PHerc1218 | PHerc1447 | PHerc1545 |
|---|---:|---:|---:|---:|---:|---:|---:|
| scroll-layers | 46.70% | 53.47% | 92.94% | 70.78% | 46.24% | 53.17% | 70.89% |
| villa | 0.00% | 30.90% | 86.98% | 0.87% | 39.93% | 57.81% | 26.85% |
| refit | 21.61% | 44.53% | 85.24% | 2.03% | 25.69% | 50.09% | 43.98% |
| accepted | 23.74% | 62.89% | 88.60% | 13.14% | 42.36% | 66.19% | 58.45% |

## Rerun versus the original publication

An exact row matches all eleven metrics. Coverage differences below are absolute percentage points per start before any scroll weighting. An undefined reverse precision means at least one scroll had no active starts for that method. CPU interpolation, numerical precision and ties in nearest-point scoring can affect comparisons.

| Method | Exact rows | Same coverage | Mean gap | Largest gap |
|---|---:|---:|---:|---:|
| accepted | 1/24 | 4/24 | 1.295 | 6.944 |
| refit | 3/24 | 6/24 | 1.107 | 10.069 |
| villa | 8/24 | 11/24 | 1.606 | 22.222 |

[Attribution and licenses](../DATA_SOURCES.md)
