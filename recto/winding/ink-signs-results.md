# Does the 3D prediction preserve the shape of letters?

A classifier trained on photographs of other papyri assigned the correct identities to **206 of 229 pairs** of published signs using Ink Cube. With a free choice among the 24 Greek letters it got **20 of 52** right. The first task gives it the two possible identities and asks which belongs in which box. The second shows how much information is still missing, particularly on PHerc. 846A.

**What the test knows.** The 3D predictor receives raw 256³ CT crops and a frozen Argus v3 reader. The evaluator knows each published box, surface and reading orientation and samples the predicted field there. It also measures the same field 12 voxels to either side. It uses no language model. This checks stroke information at known locations. It leaves discovery, segmentation and reading new text untested.

[Plan fixed before scoring](https://github.com/andreaenea0/scroll-layers/blob/fcbe3787ea6ff414e365f19ec4523fc9d8c2ab49/recto/winding/ink-signs.md#controls-and-decision) · [Reproduce the scores](ink-signs-control.md#reproduce-the-control) · [Aggregate JSON](ink-signs-results.json) · [Source credits and licenses](ink-signs.md#inputs)

## Same judge, same 52 signs

| Input to the judge | Pairs correct | Equal weight per scroll | Top choice among 24 | Permutation p |
|---|---:|---:|---:|---:|
| [Published reading maps](ink-signs-control.md) | 223/229 | 97.94% | 28/52 | 1/10,001 |
| Argus given the surface and written side | 215/229 | 94.10% | 32/52 | 1/10,001 |
| **Ink Cube at the published surface** | **206/229** | **92.60%** | **20/52** | **1/10,001** |
| Ink Cube at −12 voxels | 140/229 | 59.04% | 6/52 | 0.0914 |
| Ink Cube at +12 voxels | 151/229 | 64.55% | 9/52 | 0.0148 |

**The primary check passed.** The pair score at the surface exceeded chance (50%) and the average at the displaced locations (61.79%). No within-canvas shuffle out of 10,000 matched the central score. The one-sided permutation test shuffles identities and preserves label counts on each canvas. Pairs share signs. Counts and equal-scroll percentages have different denominators. A displaced location can still carry signal or land on a different sheet.

## Each source

Pair counts for the same set of boxes on each canvas. The last two columns count individual signs.

| PHerc. · source | Pairs | Ink Cube | −12 | +12 | Known surface | Ink Cube top choice | Known surface top choice |
|---|---:|---:|---:|---:|---:|---:|---:|
| 306B · de Meij | 1 | 1 | 0 | 1 | 1 | 1/2 | 1/2 |
| 306B · Warner and Bodill | 34 | 32 | 23 | 31 | 33 | 4/9 | 5/9 |
| 343 · Nieuwlaar | 14 | 14 | 8 | 7 | 14 | 5/6 | 6/6 |
| 211 · Aranke | 50 | 43 | 18 | 30 | 39 | 3/11 | 2/11 |
| 358 · Pommeret | 43 | 42 | 27 | 23 | 41 | 3/10 | 7/10 |
| 846A · Chen | 87 | 74 | 64 | 59 | 87 | 4/14 | 11/14 |

On PHerc. 846A, providing the mesh raised the top-choice count from 4 to 11 of 14. On PHerc. 211 even the mesh gave only 2 of 11. Pair assignment can remain high when the classifier would choose a third identity on its own.

| Overlapping subsets fixed in advance | Input | Correct pairs | Mean across scrolls with pairs | Top choice |
|---|---|---:|---:|---:|
| Author boxes | Ink Cube | 53/54 | 99.22% | 8/17 |
| Author boxes | −12 | 35/54 | 47.60% | 1/17 |
| Author boxes | +12 | 29/54 | 67.83% | 1/17 |
| Author boxes | Known surface | 52/54 | 98.45% | 13/17 |
| `prize_3d` | Ink Cube | 44/51 | 93.00% | 4/14 |
| `prize_3d` | −12 | 18/51 | 18.00% | 0/14 |
| `prize_3d` | +12 | 31/51 | 80.00% | 2/14 |
| `prize_3d` | Known surface | 40/51 | 89.00% | 4/14 |

The `prize_3d` subset has one pair from 306B and 50 from 211. Its equal-scroll mean is sensitive to that one decision. Only signs already marked sure with a single candidate enter these tests. The underlying published interpretations can themselves be revised.

We thank Yohann Tschudi for [HercuLabels and its source teams](ink-signs.md#inputs), Chase Hendrick for the [O5 classifier and CC BY 4.0 weights](ink-signs.md#one-frozen-judge), the Hell-Char authors, the [Argus team and CT providers](../../DATA_SOURCES.md#ink-from-raw-ct-crops). The CT data are used under [CC BY-NC 4.0](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/LICENSE.txt). No crops, individual predictions or readings are distributed here.
