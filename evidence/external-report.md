# External ATLAS check on 216 starts from 15 additional scrolls

The default solver used six development scrolls. Its optional filter was explored on those six and the seven published comparison scrolls. This table uses a separate geometry-based selection on the remaining 15. Two also have a separate native TIFXYZ check. Sample sizes vary by scroll. PHerc1451 has only two starts. Each scroll gets the same weight for coverage and reverse precision.

| Method | Coverage | Reverse precision | Starts with faces | Active scrolls | Distant faces | Pooled rate | Folded |
|---|---:|---:|---:|---:|---:|---:|---:|
| Fiber check | 47.48% | 95.90% | 156/216 | 15/15 | 42/16094 | 0.261% | 0 |
| Default | 59.89% | 90.70% | 192/216 | 15/15 | 221/21797 | 1.014% | 0 |

## Paired coverage differences in percentage points

The table reports Fiber check minus each alternative. Intervals use 10,000 paired draws within scrolls by start and by occupied spatial cube (129 cubes of side 1,024 voxels). The last two columns use only starts with central faces for both methods. A dash means some scrolls had no eligible starts for that statistic.

| Alternative | Difference | 95% by start | 95% by block | Shared starts | Shared scrolls | Filter precision | Alternative precision |
|---|---:|---:|---:|---:|---:|---:|---:|
| Default | -12.42 | [-14.86, -10.05] | [-14.72, -9.90] | 156 | 15/15 | 95.90% | 93.51% |

## All scrolls

| Scroll | Starts | Fiber check | Default |
|---|---:|---:|---:|
| PHerc0009B | 16 | 55.47% | 60.12% |
| PHerc0175B | 16 | 53.74% | 71.67% |
| PHerc0191 | 16 | 62.83% | 69.50% |
| PHerc0211 | 16 | 55.70% | 62.09% |
| PHerc0257 | 16 | 14.76% | 32.88% |
| PHerc0268 | 16 | 47.55% | 69.85% |
| PHerc0343 | 16 | 54.19% | 62.40% |
| PHerc0358 | 16 | 68.36% | 81.08% |
| PHerc0483A | 16 | 12.53% | 24.88% |
| PHerc0483B | 16 | 37.93% | 50.64% |
| PHerc0490A | 6 | 59.78% | 63.77% |
| PHerc0490B | 16 | 8.39% | 19.54% |
| PHerc0813 | 16 | 49.71% | 68.08% |
| PHerc0841 | 16 | 53.96% | 70.21% |
| PHerc1451 | 2 | 77.26% | 91.67% |

Entries in this last table are coverage. The reference is an existing mesh. These percentages do not certify sheet identity or text recovery. [Filter plan](fiber-plan.json) · [Data and licenses](../DATA_SOURCES.md)
