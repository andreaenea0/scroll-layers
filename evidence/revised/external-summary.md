# External ATLAS check on 216 starts from 15 additional scrolls

The default solver used six development scrolls. Its optional filter was explored on those six and the seven published comparison scrolls. This table uses a separate geometry-based selection on the remaining 15. Two also have a separate native TIFXYZ check. Sample sizes vary by scroll. PHerc1451 has only two starts. Each scroll gets the same weight for coverage and reverse precision.

| Method | Coverage | Reverse precision | Starts with faces | Active scrolls | Distant faces | Pooled rate | Folded |
|---|---:|---:|---:|---:|---:|---:|---:|
| Fiber check | 46.22% | 96.23% | 156/216 | 15/15 | 38/15257 | 0.249% | 0 |
| Default | 58.39% | 90.99% | 192/216 | 15/15 | 211/20869 | 1.011% | 0 |
| Villa 0.50 | 24.51% | — | 72/216 | 13/15 | 22/7437 | 0.296% | 0 |
| CT refit | 29.82% | 96.05% | 130/216 | 15/15 | 9/9549 | 0.094% | 0 |
| CT accept | 41.54% | 96.42% | 172/216 | 15/15 | 25/13216 | 0.189% | 0 |

## Paired coverage differences in percentage points

The table reports Fiber check minus each alternative. Intervals use 10,000 paired draws within scrolls by start and by occupied spatial cube (129 cubes of side 1,024 voxels). The last two columns use only starts with central faces for both methods. A dash means some scrolls had no eligible starts for that statistic.

| Alternative | Difference | 95% by start | 95% by block | Shared starts | Shared scrolls | Filter precision | Alternative precision |
|---|---:|---:|---:|---:|---:|---:|---:|
| Default | -12.16 | [-14.44, -9.94] | [-14.37, -9.79] | 156 | 15/15 | 96.23% | 93.82% |
| Villa 0.50 | +21.71 | [+16.89, +26.75] | [+16.24, +26.91] | 68 | 13/15 | — | — |
| CT refit | +16.40 | [+12.48, +20.26] | [+12.53, +20.80] | 110 | 15/15 | 96.92% | 96.13% |
| CT accept | +4.68 | [+0.90, +8.66] | [+0.78, +8.53] | 141 | 15/15 | 95.98% | 97.00% |

## All scrolls

| Scroll | Starts | Fiber check | Default | Villa 0.50 | CT refit | CT accept |
|---|---:|---:|---:|---:|---:|---:|
| PHerc0009B | 16 | 55.25% | 59.91% | 13.39% | 18.95% | 37.09% |
| PHerc0175B | 16 | 53.74% | 71.67% | 0.15% | 13.96% | 23.77% |
| PHerc0191 | 16 | 62.01% | 68.75% | 32.23% | 36.62% | 51.18% |
| PHerc0211 | 16 | 54.32% | 60.76% | 21.23% | 45.55% | 56.48% |
| PHerc0257 | 16 | 14.76% | 32.88% | 0.52% | 6.04% | 12.87% |
| PHerc0268 | 16 | 47.55% | 69.85% | 3.03% | 10.64% | 27.00% |
| PHerc0343 | 16 | 54.19% | 62.40% | 32.19% | 35.02% | 47.20% |
| PHerc0358 | 16 | 53.88% | 66.17% | 42.90% | 48.44% | 57.27% |
| PHerc0483A | 16 | 12.53% | 24.88% | 6.90% | 17.37% | 28.22% |
| PHerc0483B | 16 | 37.77% | 50.48% | 2.46% | 21.92% | 26.48% |
| PHerc0490A | 6 | 59.75% | 63.14% | 32.20% | 32.12% | 42.45% |
| PHerc0490B | 16 | 8.39% | 19.54% | 0.00% | 7.06% | 14.82% |
| PHerc0813 | 16 | 49.42% | 67.80% | 28.12% | 37.65% | 57.41% |
| PHerc0841 | 16 | 50.87% | 66.96% | 55.78% | 55.38% | 65.76% |
| PHerc1451 | 2 | 78.91% | 90.62% | 96.53% | 60.59% | 75.09% |

Entries in this last table are coverage. The reference is an existing mesh. These percentages do not certify sheet identity or text recovery. [Filter plan](../fiber-plan.json) · [Data and licenses](../../DATA_SOURCES.md)
