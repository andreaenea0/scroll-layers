# Can a reader use more of the ink near one seed?

[HercuLabels corrected four input files](https://github.com/dreamskid/herculabels/commit/051174c4b1c7f9b4cf33deff6b9d87c002763bdc) after this run. They affect 55 of 104 windows. The [49-window sensitivity analysis](disk-revision.md) excludes those files.

[Protocol fixed before scoring](https://github.com/andreaenea0/scroll-layers/blob/729a214f773faf7c9d18991e8510fdd4092708ac/recto/winding/disk-reader-plan.md) · [104 paired windows](disk-reader.csv) · [Trace and score](disk_reader.py) · [Summarize](disk_report.py) · [Sample a disk](disk-reader-plan.md#get-a-ct-stack)

**Starting from one non-ink XYZ, Disk supplied a Reader V4 score at 9,137 of 9,437 labeled ink positions. Vesuvius Seed Surface supplied 6,355.** Using the same frozen reader on the matching CT, the mean score that gives missed positives zero credit rose from **38.19% to 50.28%**. Disk won 70 windows, tied three and lost 31. It cleared both criteria set in advance. The mean rose on each of five scrolls. PHerc. 139 contributes only two windows.

Most of the gain comes from reaching more positions. On common predictions, the increase is **1.44 percentage points**. In the 28 windows with complete support for both, the mean change is **−0.53 points**. Disk also intersects the wrong depth more often. Keep the new grid separate and inspect neighboring CT slices.

## Same labeled points and weights

One window gets one vote. We retain all 48,466 evaluations of public ink and non-ink annotations in the fixed annuli. This includes repeated points between windows and 47,940 distinct pixel locations counted within windows. The [104-stroke experiment](strokes-results.md) used only positives from the selected stroke and tested geometry. Here every eligible annotation on the same canvas enters, including nearby strokes.

| Measure | Windows | Seed Surface | Disk | Disk wins / ties / losses |
|---|---:|---:|---:|---:|
| AP with zero credit for missed ink, primary | 104 | 38.19% | 50.28% | 70 / 3 / 31 |
| Standard AP, missing tied last | 104 | 44.99% | 51.09% | 59 / 3 / 42 |
| AUROC, missing tied last | 104 | 65.01% | 73.37% | 60 / 2 / 42 |
| AP on common predictions | 75 | 59.25% | 60.69% | 40 / 0 / 35 |
| AP on common predictions within 4 voxels on both raw grids | 70 | 59.37% | 60.68% | 39 / 0 / 31 |
| Primary score on the single-band subset | 83 | 47.41% | 60.44% | 53 / 2 / 28 |

The primary score is average precision (AP) on the returned scores multiplied by the fraction of all positives returned. A blank window scores zero. Standard AP with all predictions missing gives the prevalence. The last three rows require at least ten positives and ten negatives per window in the subset. The last row uses a single narrow run of M7 along the annotation normal. This filter cannot exclude adjacent-sheet echoes. Methods never receive ground-truth normals to trace or select an offset.

| Scroll | Windows | Primary, Seed Surface | Primary, Disk | Disk wins / ties / losses | Standard AP, Seed Surface → Disk |
|---|---:|---:|---:|---:|---:|
| PHerc0139 | 2 | 61.53% | 85.76% | 1 / 0 / 1 | 62.96% → 85.76% |
| PHerc0500P2 | 19 | 48.46% | 59.58% | 14 / 0 / 5 | 56.28% → 60.06% |
| PHerc0814 | 5 | 46.99% | 61.86% | 4 / 0 / 1 | 54.03% → 61.86% |
| PHerc0841 | 36 | 31.63% | 44.30% | 26 / 2 / 8 | 40.50% → 45.46% |
| PHerc1447 | 42 | 37.00% | 48.13% | 25 / 1 / 16 | 41.79% → 48.91% |

The equal-scroll primary mean is 45.12% → 59.93%. These paired sites were selected near known ink. Many share a canvas. Measurements are descriptive, with no inference about the prevalence of ink in an unmarked volume or about independent unseen manuscripts.

## Where the scores come apart

- **Coverage.** A prediction was returned at 30,020 versus 47,163 positions, including 29,969 positions in common. Of the 73 windows with strictly more Disk support, it won 56. Complete-support counts and this decomposition are follow-up diagnostics.
- **Geometry.** Using the actual output triangles, positions within two voxels rose from 21,326 to 27,829. Intersections more than eight through 24 voxels away also rose, **283 → 1,518**. This counts the nearest admissible intersection along the annotated normal. Missing intersections are separate. A window can win on ink while having more large geometric errors, as happened in 27 of the 70 primary wins.
- **Worst loss.** PHerc. 841, canvas 1, stroke 4. Disk returned 473 of 519 scores versus 104, yet its primary score fell from 82.90% to 26.99%. At canvas 3, stroke 5 both returned all 634 scores and Disk lost 32.63 points.
- **Biggest gain.** PHerc. 1447, canvas 6, stroke 19. Seed Surface returned no scores and Disk returned all 415, with 90.34% primary AP. That is a coverage win. It supplies no comparison on common support.

## Reproduce

Run the [scoring protocol](disk-reader-plan.md#reproduce) then

```sh
python3 -m recto.winding.disk_report scores disk-reader.csv
```

We used Python 3.12 on CPU, NumPy 2.3.5, SciPy 1.16.3, PyArrow 21.0.0, tifffile 2025.10.16, PyTorch 2.10.0 and scikit-learn 1.9.1. The CSV rounds floating-point values to eight decimal places. Empty subset entries are ineligible windows. No reconstructed text or reader images are distributed. See [data credits and terms](../../DATA_SOURCES.md).
