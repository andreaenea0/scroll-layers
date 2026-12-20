# Seven-point sheet extension · fiber-check

Each of the 7 scrolls has equal weight. Coverage includes every start, even when tracing stops. Reverse precision averages the matched fractions on starts with predicted faces. The distant rate pools all predicted faces across scrolls.

| Method | Coverage | Reverse precision | Usable starts | Distant faces | Distant rate | Folded faces |
|---|---:|---:|---:|---:|---:|---:|
| fiber-check | 49.86% | 96.26% | 347/439 | 97/36726 | 0.264% | 0 |
| villa | 23.82% | 86.90% | 176/439 | 190/18831 | 1.009% | 0 |
| villa40 | 31.16% | 87.25% | 223/439 | 368/25361 | 1.451% | 0 |
| villa30 | 41.12% | 82.34% | 296/439 | 885/34961 | 2.531% | 13 |
| villa20 | 56.09% | 75.96% | 382/439 | 2594/51732 | 5.014% | 15 |
| villa10 | 67.48% | 72.28% | 425/439 | 5035/67624 | 7.446% | 45 |
| unfiltered | 53.49% | 85.36% | 404/439 | 972/41767 | 2.327% | 0 |
| refit | 31.86% | 94.82% | 292/439 | 78/22828 | 0.342% | 0 |
| risk10 | 46.33% | 89.19% | 373/439 | 512/34520 | 1.483% | 0 |
| accepted | 42.11% | 94.96% | 366/439 | 174/29495 | 0.590% | 0 |

## Coverage difference in percentage points · fiber-check minus each alternative

Paired 95% intervals use 10,000 bootstrap draws within scrolls and seed 151215. Spatial draws resample 266 occupied 1,024-voxel cubes, keeping starts in each cube together. Precision columns use only starts where both methods returned faces. A dash indicates an undefined rate.

| Alternative | Difference | By start | By block | Lowest scroll difference | Shared starts | fiber-check precision | Alternative precision |
|---|---:|---:|---:|---:|---:|---:|---:|
| villa | +26.04 | [+22.31, +29.77] | [+22.42, +29.86] | +18.78 | 163 | 97.30% | 89.25% |
| villa40 | +18.70 | [+15.02, +22.43] | [+14.95, +22.61] | +9.48 | 207 | 97.49% | 87.76% |
| villa30 | +8.74 | [+5.05, +12.37] | [+5.07, +12.61] | -0.40 | 261 | 97.13% | 84.30% |
| villa20 | -6.23 | [-9.67, -2.77] | [-9.52, -2.81] | -10.03 | 317 | 96.70% | 80.25% |
| villa10 | -17.62 | [-21.01, -14.25] | [-20.97, -14.09] | -29.13 | 339 | 96.19% | 76.84% |
| unfiltered | -3.63 | [-6.64, -0.59] | [-6.54, -0.60] | -10.59 | 327 | 96.56% | 89.48% |
| refit | +18.00 | [+14.94, +21.19] | [+15.07, +21.02] | +13.56 | 261 | 96.66% | 95.44% |
| risk10 | +3.53 | [+0.53, +6.64] | [+0.55, +6.65] | -2.59 | 313 | 96.93% | 91.79% |
| accepted | +7.75 | [+4.90, +10.64] | [+4.97, +10.70] | +4.08 | 314 | 97.21% | 96.29% |

## Coverage by scroll

| Method | PHerc0125 | PHerc0800 | PHerc0826 | PHerc1203 | PHerc1218 | PHerc1447 | PHerc1545 |
|---|---:|---:|---:|---:|---:|---:|---:|
| fiber-check | 24.21% | 54.01% | 54.59% | 57.32% | 36.21% | 72.95% | 49.73% |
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
