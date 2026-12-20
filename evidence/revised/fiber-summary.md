# Seven-point sheet extension · guarded-fe

Each of the 7 scrolls has equal weight. Coverage includes every start, even when tracing stops. Reverse precision averages the matched fractions on starts with predicted faces. The distant rate pools all predicted faces across scrolls.

| Method | Coverage | Reverse precision | Usable starts | Distant faces | Distant rate | Folded faces |
|---|---:|---:|---:|---:|---:|---:|
| guarded-fe | 49.48% | 95.99% | 348/439 | 116/36300 | 0.320% | 0 |
| villa | 23.82% | 86.90% | 176/439 | 190/18831 | 1.009% | 0 |
| villa40 | 31.16% | 87.25% | 223/439 | 368/25361 | 1.451% | 0 |
| villa30 | 41.12% | 82.34% | 296/439 | 885/34961 | 2.531% | 13 |
| villa20 | 56.09% | 75.96% | 382/439 | 2594/51732 | 5.014% | 15 |
| villa10 | 67.48% | 72.28% | 425/439 | 5035/67624 | 7.446% | 45 |
| unfiltered | 53.49% | 85.36% | 404/439 | 972/41767 | 2.327% | 0 |
| refit | 31.86% | 94.82% | 292/439 | 78/22828 | 0.342% | 0 |
| risk10 | 46.33% | 89.19% | 373/439 | 512/34520 | 1.483% | 0 |
| accepted | 42.11% | 94.96% | 366/439 | 174/29495 | 0.590% | 0 |

## Coverage difference in percentage points · guarded-fe minus each alternative

Paired 95% intervals use 10,000 bootstrap draws within scrolls and seed 151215. Spatial draws resample 266 occupied 1,024-voxel cubes, keeping starts in each cube together. Precision columns use only starts where both methods returned faces. A dash indicates an undefined rate.

| Alternative | Difference | By start | By block | Lowest scroll difference | Shared starts | guarded-fe precision | Alternative precision |
|---|---:|---:|---:|---:|---:|---:|---:|
| villa | +25.66 | [+21.95, +29.37] | [+22.06, +29.49] | +18.68 | 164 | 96.54% | 88.58% |
| villa40 | +18.32 | [+14.63, +22.02] | [+14.60, +22.20] | +9.38 | 208 | 96.94% | 87.28% |
| villa30 | +8.36 | [+4.67, +11.98] | [+4.69, +12.23] | -0.50 | 262 | 96.81% | 83.99% |
| villa20 | -6.61 | [-10.02, -3.19] | [-9.88, -3.18] | -10.52 | 318 | 96.43% | 80.00% |
| villa10 | -18.00 | [-21.39, -14.65] | [-21.31, -14.47] | -29.08 | 340 | 95.92% | 76.61% |
| unfiltered | -4.00 | [-7.00, -0.99] | [-6.91, -0.99] | -10.54 | 328 | 96.29% | 89.20% |
| refit | +17.62 | [+14.59, +20.81] | [+14.67, +20.64] | +13.28 | 261 | 96.71% | 95.44% |
| risk10 | +3.15 | [+0.16, +6.22] | [+0.16, +6.26] | -2.54 | 314 | 96.66% | 91.51% |
| accepted | +7.38 | [+4.55, +10.22] | [+4.64, +10.27] | +3.98 | 315 | 96.93% | 95.97% |

## Coverage by scroll

| Method | PHerc0125 | PHerc0800 | PHerc0826 | PHerc1203 | PHerc1218 | PHerc1447 | PHerc1545 |
|---|---:|---:|---:|---:|---:|---:|---:|
| guarded-fe | 23.93% | 53.82% | 53.93% | 57.04% | 36.25% | 72.85% | 48.56% |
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
