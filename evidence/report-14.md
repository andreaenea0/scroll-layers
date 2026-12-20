# Seven-point sheet extension · scroll-layers-14

Each of the 7 scrolls has equal weight. Coverage includes every start, even when tracing stops. Reverse precision averages the matched fractions on starts with predicted faces. The distant rate pools all predicted faces across scrolls.

| Method | Coverage | Reverse precision | Usable starts | Distant faces | Distant rate | Folded faces |
|---|---:|---:|---:|---:|---:|---:|
| scroll-layers-14 | 46.46% | 94.42% | 356/439 | 133/34092 | 0.390% | 0 |
| villa | 23.82% | 86.90% | 176/439 | 190/18831 | 1.009% | 0 |
| villa40 | 31.16% | 87.25% | 223/439 | 368/25361 | 1.451% | 0 |
| villa30 | 41.12% | 82.34% | 296/439 | 885/34961 | 2.531% | 13 |
| villa20 | 56.09% | 75.96% | 382/439 | 2594/51732 | 5.014% | 15 |
| villa10 | 67.48% | 72.28% | 425/439 | 5035/67624 | 7.446% | 45 |
| unfiltered | 53.49% | 85.36% | 404/439 | 972/41767 | 2.327% | 0 |
| refit | 31.86% | 94.82% | 292/439 | 78/22828 | 0.342% | 0 |
| risk10 | 46.33% | 89.19% | 373/439 | 512/34520 | 1.483% | 0 |
| accepted | 42.11% | 94.96% | 366/439 | 174/29495 | 0.590% | 0 |

## Coverage difference in percentage points · scroll-layers-14 minus each alternative

Paired 95% intervals use 10,000 bootstrap draws within scrolls and seed 151215. Spatial draws resample 266 occupied 1,024-voxel cubes, keeping starts in each cube together. Precision columns use only starts where both methods returned faces. A dash indicates an undefined rate.

| Alternative | Difference | By start | By block | Lowest scroll difference | Shared starts | scroll-layers-14 precision | Alternative precision |
|---|---:|---:|---:|---:|---:|---:|---:|
| villa | +22.64 | [+19.02, +26.34] | [+19.05, +26.44] | +13.54 | 164 | 96.48% | 88.42% |
| villa40 | +15.29 | [+11.65, +19.04] | [+11.65, +19.14] | +4.25 | 206 | 96.68% | 87.15% |
| villa30 | +5.34 | [+1.70, +8.98] | [+1.77, +9.10] | -5.63 | 263 | 95.55% | 82.23% |
| villa20 | -9.63 | [-12.98, -6.26] | [-12.93, -6.20] | -14.81 | 321 | 94.88% | 78.32% |
| villa10 | -21.02 | [-24.31, -17.69] | [-24.30, -17.59] | -27.72 | 347 | 94.21% | 75.48% |
| unfiltered | -7.03 | [-9.97, -4.03] | [-10.00, -4.02] | -11.38 | 333 | 94.43% | 87.72% |
| refit | +14.60 | [+11.72, +17.60] | [+11.85, +17.41] | +11.75 | 260 | 96.35% | 94.93% |
| risk10 | +0.13 | [-2.78, +3.05] | [-2.82, +3.11] | -3.77 | 316 | 95.51% | 90.25% |
| accepted | +4.35 | [+1.57, +7.19] | [+1.56, +7.23] | -1.15 | 314 | 95.11% | 95.14% |

## Coverage by scroll

| Method | PHerc0125 | PHerc0800 | PHerc0826 | PHerc1203 | PHerc1218 | PHerc1447 | PHerc1545 |
|---|---:|---:|---:|---:|---:|---:|---:|
| scroll-layers-14 | 22.40% | 52.16% | 52.21% | 51.01% | 37.62% | 67.72% | 42.09% |
| villa | 4.45% | 16.92% | 30.67% | 29.30% | 14.37% | 54.17% | 16.82% |
| villa40 | 9.42% | 26.90% | 37.03% | 37.30% | 22.81% | 63.47% | 21.22% |
| villa30 | 15.09% | 38.46% | 47.13% | 46.38% | 33.18% | 73.35% | 34.28% |
| villa20 | 28.49% | 53.26% | 64.45% | 62.74% | 46.24% | 80.54% | 56.90% |
| villa10 | 42.02% | 64.70% | 75.94% | 71.46% | 65.34% | 83.92% | 68.97% |
| unfiltered | 28.72% | 54.25% | 60.53% | 58.74% | 46.80% | 71.90% | 53.47% |
| refit | 10.65% | 33.19% | 40.09% | 38.13% | 19.39% | 52.97% | 28.60% |
| risk10 | 21.41% | 46.64% | 54.07% | 51.03% | 38.79% | 66.51% | 45.86% |
| accepted | 18.08% | 43.29% | 49.45% | 45.72% | 31.02% | 68.87% | 38.32% |

## Reference replay

The aggregate check matched 1,661 entries in the supplied reference tables within 2e-12. This reuses the supplied per-start scores. It does not rerun inference or establish physical sheet identity.

[CanadaApollo6 evaluation records](https://huggingface.co/CanadaApollo6/sheet-tracer-ct-accept/tree/36262f70820155b196e5c2cd3468923011e34201/eval) · [Villa PR 3024](https://github.com/ScrollPrize/villa/pull/3024)
