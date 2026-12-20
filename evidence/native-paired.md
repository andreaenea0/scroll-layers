# External ATLAS check on 216 starts from 15 additional scrolls

The default solver used six development scrolls. Its optional filter was explored on those six and the seven published comparison scrolls. This table uses a separate geometry-based selection on the remaining 15. Two also have a separate native TIFXYZ check. Sample sizes vary by scroll. PHerc1451 has only two starts. Each scroll gets the same weight for coverage and reverse precision.

| Method | Coverage | Reverse precision | Starts with faces | Active scrolls | Distant faces | Pooled rate | Folded |
|---|---:|---:|---:|---:|---:|---:|---:|
| Fiber check | 47.48% | 95.90% | 156/216 | 15/15 | 42/16094 | 0.261% | 0 |
| Default | 59.89% | 90.70% | 192/216 | 15/15 | 221/21797 | 1.014% | 0 |
| Villa 0.50 | 24.51% | — | 72/216 | 13/15 | 22/7437 | 0.296% | 0 |
| CT refit | 29.82% | 96.05% | 130/216 | 15/15 | 9/9549 | 0.094% | 0 |
| CT accept | 41.54% | 96.42% | 172/216 | 15/15 | 25/13216 | 0.189% | 0 |

## Paired coverage differences in percentage points

The table reports Fiber check minus each alternative. Intervals use 10,000 paired draws within scrolls by start and by occupied spatial cube (129 cubes of side 1,024 voxels). The last two columns use only starts with central faces for both methods. A dash means some scrolls had no eligible starts for that statistic.

| Alternative | Difference | 95% by start | 95% by block | Shared starts | Shared scrolls | Filter precision | Alternative precision |
|---|---:|---:|---:|---:|---:|---:|---:|
| Default | -12.42 | [-14.86, -10.05] | [-14.72, -9.90] | 156 | 15/15 | 95.90% | 93.51% |
| Villa 0.50 | +22.97 | [+18.10, +28.14] | [+17.27, +28.31] | 68 | 13/15 | — | — |
| CT refit | +17.66 | [+13.77, +21.57] | [+13.72, +22.11] | 110 | 15/15 | 96.66% | 96.13% |
| CT accept | +5.94 | [+2.06, +9.97] | [+1.83, +9.89] | 141 | 15/15 | 95.66% | 97.00% |

## All scrolls

| Scroll | Starts | Fiber check | Default | Villa 0.50 | CT refit | CT accept |
|---|---:|---:|---:|---:|---:|---:|
| PHerc0009B | 16 | 55.47% | 60.12% | 13.39% | 18.95% | 37.09% |
| PHerc0175B | 16 | 53.74% | 71.67% | 0.15% | 13.96% | 23.77% |
| PHerc0191 | 16 | 62.83% | 69.50% | 32.23% | 36.62% | 51.18% |
| PHerc0211 | 16 | 55.70% | 62.09% | 21.23% | 45.55% | 56.48% |
| PHerc0257 | 16 | 14.76% | 32.88% | 0.52% | 6.04% | 12.87% |
| PHerc0268 | 16 | 47.55% | 69.85% | 3.03% | 10.64% | 27.00% |
| PHerc0343 | 16 | 54.19% | 62.40% | 32.19% | 35.02% | 47.20% |
| PHerc0358 | 16 | 68.36% | 81.08% | 42.90% | 48.44% | 57.27% |
| PHerc0483A | 16 | 12.53% | 24.88% | 6.90% | 17.37% | 28.22% |
| PHerc0483B | 16 | 37.93% | 50.64% | 2.46% | 21.92% | 26.48% |
| PHerc0490A | 6 | 59.78% | 63.77% | 32.20% | 32.12% | 42.45% |
| PHerc0490B | 16 | 8.39% | 19.54% | 0.00% | 7.06% | 14.82% |
| PHerc0813 | 16 | 49.71% | 68.08% | 28.12% | 37.65% | 57.41% |
| PHerc0841 | 16 | 53.96% | 70.21% | 55.78% | 55.38% | 65.76% |
| PHerc1451 | 2 | 77.26% | 91.67% | 96.53% | 60.59% | 75.09% |

Entries in this last table are coverage. The reference is an existing mesh. These percentages do not certify sheet identity or text recovery. [Filter plan](fiber-plan.json) · [Data and licenses](../DATA_SOURCES.md)
