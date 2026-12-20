# Seven-point sheet extension · scroll-layers-12

Each of the 7 scrolls has equal weight. Coverage includes every start, even when tracing stops. Reverse precision averages the matched fractions on starts with predicted faces. The distant rate pools all predicted faces across scrolls.

| Method | Coverage | Reverse precision | Usable starts | Distant faces | Distant rate | Folded faces |
|---|---:|---:|---:|---:|---:|---:|
| scroll-layers-12 | 36.61% | 97.04% | 316/439 | 51/26231 | 0.194% | 0 |
| villa | 23.82% | 86.90% | 176/439 | 190/18831 | 1.009% | 0 |
| villa40 | 31.16% | 87.25% | 223/439 | 368/25361 | 1.451% | 0 |
| villa30 | 41.12% | 82.34% | 296/439 | 885/34961 | 2.531% | 13 |
| villa20 | 56.09% | 75.96% | 382/439 | 2594/51732 | 5.014% | 15 |
| villa10 | 67.48% | 72.28% | 425/439 | 5035/67624 | 7.446% | 45 |
| unfiltered | 53.49% | 85.36% | 404/439 | 972/41767 | 2.327% | 0 |
| refit | 31.86% | 94.82% | 292/439 | 78/22828 | 0.342% | 0 |
| risk10 | 46.33% | 89.19% | 373/439 | 512/34520 | 1.483% | 0 |
| accepted | 42.11% | 94.96% | 366/439 | 174/29495 | 0.590% | 0 |

## Coverage difference in percentage points · scroll-layers-12 minus each alternative

Paired 95% intervals use 10,000 bootstrap draws within scrolls and seed 151215. Spatial draws resample 266 occupied 1,024-voxel cubes, keeping starts in each cube together. Precision columns use only starts where both methods returned faces. A dash indicates an undefined rate.

| Alternative | Difference | By start | By block | Lowest scroll difference | Shared starts | scroll-layers-12 precision | Alternative precision |
|---|---:|---:|---:|---:|---:|---:|---:|
| villa | +12.79 | [+9.31, +16.35] | [+9.29, +16.54] | +4.23 | 152 | 98.46% | 88.72% |
| villa40 | +5.44 | [+1.92, +9.05] | [+1.84, +9.17] | -5.06 | 192 | 98.27% | 87.43% |
| villa30 | -4.51 | [-8.05, -0.93] | [-8.06, -0.80] | -14.95 | 243 | 96.85% | 82.78% |
| villa20 | -19.48 | [-22.80, -16.11] | [-22.79, -16.03] | -23.83 | 289 | 96.79% | 79.38% |
| villa10 | -30.87 | [-34.16, -27.53] | [-34.16, -27.36] | -36.39 | 307 | 96.96% | 76.78% |
| unfiltered | -16.88 | [-19.84, -13.86] | [-19.81, -13.86] | -20.41 | 296 | 96.86% | 89.00% |
| refit | +4.75 | [+2.03, +7.53] | [+2.15, +7.39] | +0.80 | 239 | 97.50% | 95.14% |
| risk10 | -9.72 | [-12.59, -6.79] | [-12.65, -6.72] | -13.19 | 286 | 97.09% | 90.75% |
| accepted | -5.50 | [-8.18, -2.76] | [-8.19, -2.69] | -10.47 | 287 | 97.19% | 95.55% |

## Coverage by scroll

| Method | PHerc0125 | PHerc0800 | PHerc0826 | PHerc1203 | PHerc1218 | PHerc1447 | PHerc1545 |
|---|---:|---:|---:|---:|---:|---:|---:|
| scroll-layers-12 | 13.21% | 40.90% | 40.88% | 40.85% | 28.95% | 58.40% | 33.06% |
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
