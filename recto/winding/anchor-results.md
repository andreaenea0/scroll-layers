# One-point sampling on 31 separate ink windows

[Protocol frozen before scoring](https://github.com/andreaenea0/scroll-layers/blob/c0576666566fd56320eeeed2d649d35ecb50d191/recto/winding/anchor-plan.md) · [Per-window scores](anchor-results.json) · [Run the tool](anchor.md) · [Site selection and alignment](anchor-plan.md) · [Data terms](../../DATA_SOURCES.md)

Starting from **one known XYZ point per window**, the local M7 tracer returned a chart at 28 of 31 sites. With identical masks and the same Reader V4 weights, smooth sampling raised mean average precision (AP) from **61.52% to 70.15%**, an increase of **8.62 percentage points** before rounding. It won 24 comparisons and lost four. It met the [decision rule](anchor-plan.md#fixed-comparison-and-decision) and both groups improved separately.

Rendering directly on the entire registered mesh reached **81.16% AP** at the same accepted locations. This comparison uses full reference geometry and direct pixel registration. It shows a substantial remaining gap, especially at windows with incomplete coverage.

## Fixed cases and controls

| Test group | Accepted | Supervised on accepted windows | Supported | Raw AP | Smooth AP | Wins | Full mesh AP |
|---|---:|---:|---:|---:|---:|---:|---:|
| Native | 12/12 | 652,220 | 517,819 | 62.36% | 73.21% | 11/12 | 87.63% |
| Transferred | 16/19 | 1,345,204 | 1,209,399 | 60.89% | 67.85% | 13/16 | 76.32% |
| Combined | 28/31 | 1,997,424 | 1,727,218 | 61.52% | 70.15% | 24/28 | 81.16% |

Each accepted window counts equally. The combined AUROC changes from 69.09% to 76.68%. There are 745,015 annotated ink pixels among 1,997,424 supervised pixels in accepted regions. Both methods have exactly 1,727,218 supported matches. Positions with missing support rank last. The reference render requires the whole known mesh, while the two sampling variants share a one-point input and a single M7 trace.

Counting the three declined cases as zero gives **55.57% raw and 63.36% smooth** over all 31 sites. The reference control has no declines and reaches 81.61% across the 31. Cases 44, 45 and 50 were declined at the four-voxel geometry gate. In particular, the reference scores highly at 44 and 50.

**Losses** occur at 37, 43, 48 and 56. Coverage can dominate a window. At site 36, just 3,095 of 45,175 supervised pixels have a prediction. Rounding hides the small AP gain there. At 51, even the registered-surface reader has very low AP with only 2,360 labeled ink pixels out of 50,805. The label distribution, registration and reader all affect these numbers.

The same public Reader V4 may have been trained on these labels. Each window is disjoint from the development windows in label coordinates, but neighboring windows on one scroll need not be statistically independent. The test measures ink ranking at known locations. It does not show a new reading.

## Every window

| ID | Registered winding | Supervised | Supported | Original AP | Smooth AP | Full mesh AP |
|---:|---:|---:|---:|---:|---:|---:|
| 30 | w035 | 60,182 | 57,402 | 74.61% | 95.59% | 96.94% |
| 31 | w035 | 33,420 | 33,320 | 89.12% | 98.34% | 96.60% |
| 32 | w035 | 25,685 | 14,662 | 17.40% | 17.87% | 84.25% |
| 33 | w040 | 68,509 | 60,362 | 84.33% | 86.71% | 94.06% |
| 34 | w040 | 64,725 | 43,708 | 60.32% | 67.23% | 97.79% |
| 35 | w040 | 53,385 | 53,385 | 41.69% | 68.80% | 68.81% |
| 36 | w040 | 45,175 | 3,095 | 54.59% | 54.63% | 96.67% |
| 37 | w040 | 20,994 | 17,737 | 34.58% | 30.20% | 42.56% |
| 38 | w041 | 76,308 | 76,162 | 86.74% | 92.47% | 91.37% |
| 39 | w044 | 90,775 | 48,267 | 74.39% | 78.67% | 90.49% |
| 40 | w044 | 88,585 | 85,242 | 67.58% | 93.60% | 95.80% |
| 41 | w044 | 24,477 | 24,477 | 62.98% | 94.35% | 96.16% |
| 42 | w029 | 102,400 | 86,103 | 27.68% | 37.05% | 51.50% |
| 43 | w029 | 102,400 | 68,832 | 23.60% | 23.39% | 60.60% |
| 44 | w029 | 101,681 | Declined | – | – | 94.17% |
| 45 | w029 | 27,665 | Declined | – | – | 73.92% |
| 46 | w030 | 102,400 | 102,390 | 73.81% | 91.39% | 90.73% |
| 47 | w030 | 102,400 | 98,699 | 74.80% | 83.55% | 84.95% |
| 48 | w030 | 96,920 | 89,947 | 89.56% | 87.05% | 89.92% |
| 49 | w030 | 83,694 | 75,053 | 63.27% | 80.27% | 85.59% |
| 50 | w030 | 66,206 | Declined | – | – | 89.30% |
| 51 | w030 | 50,805 | 50,737 | 4.73% | 6.33% | 6.52% |
| 52 | w045 | 100,876 | 100,876 | 85.12% | 86.29% | 87.22% |
| 53 | w045 | 95,078 | 89,707 | 34.23% | 43.64% | 52.12% |
| 54 | w045 | 86,801 | 86,801 | 71.47% | 80.98% | 84.68% |
| 55 | w045 | 72,371 | 72,371 | 80.37% | 94.88% | 93.30% |
| 56 | w043 | 90,273 | 85,829 | 75.93% | 70.01% | 71.69% |
| 57 | w043 | 71,420 | 55,779 | 75.57% | 80.19% | 87.34% |
| 58 | w043 | 70,760 | 70,760 | 73.41% | 85.59% | 86.54% |
| 59 | w043 | 59,593 | 31,034 | 64.65% | 66.90% | 92.71% |
| 60 | w043 | 57,013 | 44,481 | 56.08% | 68.08% | 95.68% |

The [earlier 30-window study](anchor.md#development-results) informed the method. These 31 cases were scored after the separate protocol was published. [Reproduction commands](anchor-plan.md#run).
