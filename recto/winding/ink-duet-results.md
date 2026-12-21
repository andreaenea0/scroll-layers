# Which marks belong to which sheet?

We used [Pray Apostel’s OneSheet Duet v0.4.0](https://github.com/praysimanjuntak/onesheet/releases/tag/v0.4.0) to test whether [Ink Cube](ink-cube.md) can distinguish two separately labelled endpoints in raw CT. **Average precision was 0.85881 on PHerc. 841 and 0.67584 on PHerc. 1447**. The two supplied 3D baselines using raw CT scored lower on both scrolls. Reader and Argus on known surfaces retained higher AP on both.

[Plan fixed before evaluating our predictions](https://github.com/andreaenea0/scroll-layers/blob/8e8dadc43d9b806d4768fdde70316933630d696b/recto/winding/ink-duet.md) · [Run and score](ink-duet.md#run) · [All 84 rows including distance bands](ink-duet.csv) · [Block intervals](ink-duet-intervals.csv)

## Equal weight per scroll

The primary result is the mean of the two endpoint APs using the original field, called `source` in the files. There are 207,417 pairs and 414,834 endpoint evaluations. Every method covers every endpoint. The original, [rank and 70/30](ink-rank-results.md) variants use the same raw CT and outward direction at each crop, with no reference mesh or pair information in the voxel predictor. For STOS, Lift9, Reader and Argus we scored the arrays shipped by the benchmark author. Training, inference settings and geometry access differ across methods.

| Method | AP ↑ | Mixed order ↑ | Neighbor error ↓ | Both recovered ↑ | Blank pair error ↓ |
|---|---:|---:|---:|---:|---:|
| STOS | 0.29072 | 54.60% | 75.75% | 64.30% | 92.89% |
| Lift9 v11a | 0.28700 | 49.20% | 78.67% | 67.73% | 90.78% |
| **Ink Cube** | 0.76732 | 84.90% | 22.36% | 78.07% | 42.82% |
| Ink Cube rank | 0.67114 | 84.58% | 22.36% | 81.21% | 45.60% |
| Ink Cube 70/30 | 0.73403 | 85.23% | 21.46% | 80.67% | 42.97% |
| Reader v3 on reference | 0.78775 | 85.74% | 16.72% | 63.75% | 40.80% |
| Argus v3 on reference | 0.79666 | 86.27% | 17.36% | 60.55% | 39.45% |

- **AP** is average precision over all individual endpoints. **Mixed order** is how often the ink endpoint outranks its blank partner, giving half credit for ties.
- For the last three columns use a single cutoff per method and scroll, set by Duet at 80% recall of all positive endpoints. **Neighbor error** counts a high score on the blank partner of a mixed pair. **Both recovered** requires two hits on two ink labels. **Blank pair error** counts any hit on a pair with two blank labels.
- These are operating points selected for comparison on the labelled data. A universal 0.5 cutoff would give different results. A blank hit can arise from several causes, including misregistration, mask omissions and signal leaking across sheets.

## PHerc. 841

12,738 pairs, including 6,359 mixed, 725 both ink and 5,654 both blank. The 25,476 native-voxel queries used 35 overlapping 256³ CT crops and 241 reader calls.

| Method | AP ↑ | Mixed order ↑ | Neighbor error ↓ | Both recovered ↑ | Blank pair error ↓ |
|---|---:|---:|---:|---:|---:|
| STOS | 0.32436 | 54.11% | 73.33% | 68.97% | 90.98% |
| Lift9 v11a | 0.29301 | 44.91% | 79.70% | 69.24% | 88.01% |
| **Ink Cube** | 0.85881 | 94.17% | 8.71% | 75.86% | 21.51% |
| Ink Cube rank | 0.80073 | 94.18% | 5.49% | 86.90% | 22.83% |
| Ink Cube 70/30 | 0.82828 | 94.42% | 5.06% | 85.24% | 18.92% |
| Reader v3 on reference | 0.86848 | 91.56% | 7.47% | 64.41% | 22.55% |
| Argus v3 on reference | 0.87613 | 92.34% | 6.67% | 52.55% | 20.91% |

## PHerc. 1447

194,679 pairs, including 77,021 mixed, 13,304 both ink and 104,354 both blank. The 389,358 queries used 96 crops and 968 reader calls.

| Method | AP ↑ | Mixed order ↑ | Neighbor error ↓ | Both recovered ↑ | Blank pair error ↓ |
|---|---:|---:|---:|---:|---:|
| STOS | 0.25707 | 55.08% | 78.16% | 59.64% | 94.80% |
| Lift9 v11a | 0.28098 | 53.49% | 77.64% | 66.23% | 93.55% |
| **Ink Cube** | 0.67584 | 75.64% | 36.00% | 80.27% | 64.14% |
| Ink Cube rank | 0.54154 | 74.98% | 39.22% | 75.52% | 68.36% |
| Ink Cube 70/30 | 0.63978 | 76.05% | 37.85% | 76.10% | 67.01% |
| Reader v3 on reference | 0.70702 | 79.93% | 25.96% | 63.08% | 59.05% |
| Argus v3 on reference | 0.71718 | 80.19% | 28.04% | 68.54% | 57.99% |

On this scroll, high recovery of double positives comes with many false alarms. At the same recall, the original field triggers on **36.00% of blank partners** and on at least one endpoint of **64.14% of blank pairs**. Before assigning a mark to a winding, inspect the CT. A [separate comparison](ink-rank-results.md) shows cases where the score contrast reverses correctly but the reader still favors one winding on both sides of the reversal.

## How local is the evidence?

These are reused, spatially correlated public labels. We saw the published baseline scores and had already worked on both scrolls. No Duet data entered training, parameter tuning or model selection. We kept the preselected original field as the primary result. This comparison uses the upstream `duet_score.py` functions. It is an external research benchmark, separate from Scroll Prize judging.

Two secondary checks help interpret the result.

1. In the 50,755 PHerc. 1447 pairs separated by 12 to under 24 voxels, original AP was 0.704 and mixed order was 74.4%. Among the 25,136 pairs flagged by Duet as having one apparent gap in the CT, original AP was 0.654 and mixed order was 78.6%. The flag is imperfect. Some labelled partners may have additional intervening sheets. The [full table](ink-duet.csv) holds the overall cutoffs fixed within these subsets. Blank cells indicate an absent class.
2. With Duet’s paired block bootstrap, the 2.5th to 97.5th percentile range for original minus STOS neighbor error was −72.2 to −56.2 percentage points on PHerc. 841 and −56.1 to −27.0 on PHerc. 1447. Against Lift9 it was −92.1 to −52.7 and −57.2 to −23.4. The draws use only 14 and 42 spatial blocks, respectively. They do not measure variation across new scrolls.

For [intervals](ink-duet-intervals.csv) use `duet_score.bootstrap(table, scores, 934812)` separately with the same seed for each method. This gives 1,000 resampled block sets with threshold refitting. Subtract the comparison array from the original draw by draw before taking the 2.5, 50 and 97.5 percentiles over finite values. A row marked `zero` reports the original itself. On 841 only 897 draws contain any both-ink pairs. These descriptive intervals and subgroup checks were added after the main plan.

[Credits and data terms](../../DATA_SOURCES.md#ink-from-raw-ct-crops) · [Prediction runner](ink_duet.py) · [Original scorer](https://github.com/praysimanjuntak/onesheet/blob/7a6afc3e5a8605263a2b0b37460a94c3da871a27/duet_score.py)
