# Which surface would you open first?

Given **only a raw CT crop**, [Ink Hunt](ink-hunt.md) proposes three editable sheets. On 55 previously selected crops of PHerc. 841 and 1447, at least one proposal passed within four voxels of **9,631 of 21,139** labelled ink locations (45.56%). The strongest control found 7,189 (34.01%) with the same three attempts. The difference is 2,442 additional hits with 0.25% more grid cells. This passes the [pooled test set before scoring](https://github.com/andreaenea0/scroll-layers/blob/db0900809252c6aac8c1b77dea4b588fc65c8d2e/recto/winding/ink-hunt.md#fixed-transfer-test).

[Open the results in VC3D on your own scan](ink-store.md) · [Run the comparison](ink-hunt.md#fixed-transfer-test) · [Counts per crop](ink-hunt.csv) · [Evaluation code](ink_hunt_test.py)

## What is being measured?

The evaluator chooses cubes around known ink. It measures distances along the shared depth direction in an annulus around a known positive point. The predictor receives **neither that point nor the reference**. All four policies use the same local coordinates and tracing code. Center uses three fixed depths. Peak ranks individual scores. Weighted ranks individual scores with a preference for the interior. Vote pools the latter evidence by depth before tracing. All four returned three grids on all 55 crops.

Each hit means there is a surface nearby. It does not establish correct ink ownership or even a consistent sheet throughout the crop. Positions on the same reference that are marked blank also count for the blank coverage check. A surface should extend across blank material. A blank hit is not an ink false positive. Other sheets can contain unlabelled ink.

## Ink positions within four voxels, up to three grids

| Test | Crops | Ink | Center | Peak | Weighted | Vote |
|---|---:|---:|---:|---:|---:|---:|
| PHerc. 841 w00, development | 16 | 5,872 | 1,287 | 877 | 1,273 | 2,442 |
| PHerc. 841 …144552896 | 11 | 4,580 | 463 | 389 | 1,186 | 2,429 |
| PHerc. 841 …174252405 | 3 | 1,775 | 16 | 832 | 725 | 991 |
| PHerc. 1447 w058 | 21 | 8,040 | 899 | 3,357 | 3,127 | 4,095 |
| PHerc. 1447 w060 | 20 | 6,744 | 916 | 1,889 | 2,151 | 2,116 |
| PHerc. 841 transfer | 14 | 6,355 | 479 | 1,221 | 1,911 | 3,420 |
| PHerc. 1447 transfer | 41 | 14,784 | 1,815 | 5,246 | 5,278 | 6,211 |
| Transfer total | 55 | 21,139 | 2,294 | 6,467 | 7,189 | 9,631 |

Vote wins on three of four transfer segments. **Weighted leads on w060**, 2,151 to 2,116. Against Weighted, Vote wins 27 crops, ties 18 and loses 10. Averaging the fraction covered per crop equally gives 37.74% for Vote, 30.83% for Weighted, 31.10% for Peak and 14.51% for Center. This is a secondary summary. The development segment was used to choose the voting method. It is absent from both transfer summaries.

## Is one proposal enough?

The first three columns use the **first** surface. The next three use all three, counting a location only once per crop. The last column counts crops where some single surface contains at least half the ink within four voxels, choosing that surface retrospectively.

| Strategy | First ≤2 | First ≤4 | First ≤8 | Three ≤2 | Three ≤4 | Three ≤8 | Half in one |
|---|---:|---:|---:|---:|---:|---:|---:|
| Center | 254 | 602 | 2,183 | 983 | 2,294 | 5,294 | 6 |
| Peak | 885 | 2,098 | 3,253 | 3,363 | 6,467 | 10,406 | 19 |
| Weighted | 1,606 | 3,362 | 6,303 | 3,561 | 7,189 | 12,446 | 19 |
| Vote | 2,744 | 4,834 | 7,248 | 5,309 | 9,631 | 14,311 | 23 |

Only **23 of 55** crops passed that single-surface check with Vote. In the pooled count, selecting the best single grid per crop by hindsight gives all 9,631 Vote hits. The bottleneck is often which grid to open first. On the excluded development set, Center still leads Vote for the first proposal at four voxels, 793 to 348.

## Blank coverage and cost

There are 24,825 blank reference comparisons in the transfer set. Quads count complete grid cells across all 165 proposals per strategy, with no adjustment for overlap.

| Strategy | First ≤2 | First ≤4 | First ≤8 | Three ≤2 | Three ≤4 | Three ≤8 | Quads |
|---|---:|---:|---:|---:|---:|---:|---:|
| Center | 211 | 508 | 2,128 | 1,672 | 3,127 | 6,436 | 2,830,844 |
| Peak | 1,248 | 2,028 | 3,932 | 3,341 | 5,900 | 10,927 | 2,560,491 |
| Weighted | 2,066 | 3,703 | 6,397 | 3,678 | 7,346 | 13,278 | 2,810,061 |
| Vote | 1,966 | 4,093 | 6,742 | 4,667 | 9,386 | 15,072 | 2,817,223 |

The results concern **retrieval in selected boxes**. They cannot estimate how often a search in empty volume would return spurious candidates. The test contexts come from previous ink and tracing work. Neighboring crops and positions overlap. See [the exact selection rule](ink-trace.md#fixed-transfer-check), [PHerc. 841](ink-841.md), [PHerc. 1447](ink-1447.md) and [data and model credits](../../DATA_SOURCES.md).
