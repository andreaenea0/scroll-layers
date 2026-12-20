# Seven-point sheet extension · guarded-evaluation

Each of the 7 scrolls has equal weight. Coverage includes every start, even when tracing stops. Reverse precision averages the matched fractions on starts with predicted faces. The distant rate pools all predicted faces across scrolls.

| Method | Coverage | Reverse precision | Usable starts | Distant faces | Distant rate | Folded faces |
|---|---:|---:|---:|---:|---:|---:|
| guarded-evaluation | 58.68% | 91.59% | 387/439 | 505/44781 | 1.128% | 0 |
| villa | 23.82% | 86.90% | 176/439 | 190/18831 | 1.009% | 0 |
| villa40 | 31.16% | 87.25% | 223/439 | 368/25361 | 1.451% | 0 |
| villa30 | 41.12% | 82.34% | 296/439 | 885/34961 | 2.531% | 13 |
| villa20 | 56.09% | 75.96% | 382/439 | 2594/51732 | 5.014% | 15 |
| villa10 | 67.48% | 72.28% | 425/439 | 5035/67624 | 7.446% | 45 |
| unfiltered | 53.49% | 85.36% | 404/439 | 972/41767 | 2.327% | 0 |
| refit | 31.86% | 94.82% | 292/439 | 78/22828 | 0.342% | 0 |
| risk10 | 46.33% | 89.19% | 373/439 | 512/34520 | 1.483% | 0 |
| accepted | 42.11% | 94.96% | 366/439 | 174/29495 | 0.590% | 0 |

## Coverage difference in percentage points · guarded-evaluation minus each alternative

Paired 95% intervals use 10,000 bootstrap draws within scrolls and seed 151215. Spatial draws resample 266 occupied 1,024-voxel cubes, keeping starts in each cube together. Precision columns use only starts where both methods returned faces. A dash indicates an undefined rate.

| Alternative | Difference | By start | By block | Lowest scroll difference | Shared starts | guarded-evaluation precision | Alternative precision |
|---|---:|---:|---:|---:|---:|---:|---:|
| villa | +34.86 | [+31.19, +38.51] | [+31.23, +38.61] | +22.97 | 169 | 91.96% | 86.85% |
| villa40 | +27.51 | [+23.85, +31.23] | [+23.82, +31.28] | +13.67 | 214 | 93.40% | 87.00% |
| villa30 | +17.56 | [+13.94, +21.15] | [+13.91, +21.32] | +3.79 | 276 | 92.68% | 82.49% |
| villa20 | +2.59 | [-0.70, +5.87] | [-0.61, +5.90] | -4.50 | 346 | 91.46% | 77.93% |
| villa10 | -8.80 | [-12.02, -5.62] | [-12.01, -5.49] | -16.57 | 378 | 91.41% | 74.38% |
| unfiltered | +5.19 | [+2.27, +8.11] | [+2.27, +8.10] | -1.08 | 360 | 91.36% | 87.34% |
| refit | +26.82 | [+23.80, +29.94] | [+23.92, +29.69] | +23.80 | 272 | 93.86% | 94.97% |
| risk10 | +12.35 | [+9.42, +15.28] | [+9.39, +15.28] | +6.54 | 340 | 92.10% | 90.19% |
| accepted | +16.57 | [+13.74, +19.41] | [+13.75, +19.46] | +8.27 | 338 | 92.31% | 95.10% |

## Coverage by scroll

| Method | PHerc0125 | PHerc0800 | PHerc0826 | PHerc1203 | PHerc1218 | PHerc1447 | PHerc1545 |
|---|---:|---:|---:|---:|---:|---:|---:|
| guarded-evaluation | 36.95% | 64.67% | 64.13% | 65.65% | 49.81% | 77.14% | 52.40% |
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
