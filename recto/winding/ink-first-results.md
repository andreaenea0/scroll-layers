# Can we open the intended sheet on the first attempt?

**None of the three predeclared tests passed.** Revisiting the top three ink votes with Reader V4 increased the equal-panel score from 0.01255 to 0.07503 for Agreement. Almost that entire gain came from a single PHerc. 9B crop. On PHerc. 841 neither of these methods reached a single labelled ink location at four voxels. If a particular face matters, [place a mark on that face](ink-span.md#local-use).

[Initial comparison plan](https://github.com/andreaenea0/scroll-layers/blob/fb036b26c635dfb7cf954f402117d4570cf3594e/recto/winding/ink-first.md#three-scroll-test-fixed-before-first-surface-scoring) · [Ridges addition](https://github.com/andreaenea0/scroll-layers/blob/7bb89fe887d744daeefe230c06178008c9ead5ce/recto/winding/ink-ridges.md#additional-first-surface-test) · [Full counts and choices by crop](ink-first-results.json) · [Reproduce](ink-first.md#reproduce)

We used **36 raw CT crops** containing 522,481 eligible labelled sites, including 135,310 positives. We scored the first proposal only, without giving the methods a mark, axis, mesh or label. Readers can identify real ink on an adjacent sheet that the reference never evaluates. Recovering a particular annotated face is a different task from [ranking voxels on that face when the evaluator supplies their positions](ink-panels-results.md).

## Decisions

1. **Agreement** beat all original choices in the four-voxel mean. It beat Vote on one panel and tied on two. The plan required improvements on at least two panels. Both methods recovered exactly 3,201 ink and 3,038 blank locations on 500P2.
2. **Vote** beat Peak and Weighted in the mean, but Center scored higher. Center earned all its credit on 841.
3. **Ridges** scored 0.01347 against 0.01255 for Vote. It won on 841, tied on 9B and lost on 500P2. This also missed the two-panel requirement.

## Scores

Average precision on reached points is multiplied by the fraction of all labelled ink reached. No hits means zero. The first three numeric columns are means over the three panels, giving each scroll equal weight. The last three show each panel at the primary four-voxel threshold.

| First choice | Mean at 2 | Mean at 4 | Mean at 8 | 9B | 500P2 | 841 |
|---|---:|---:|---:|---:|---:|---:|
| Center | 0.01140 | 0.01884 | 0.01947 | 0.00000 | 0.00000 | 0.05652 |
| Peak | 0.00550 | 0.00865 | 0.01436 | 0.00000 | 0.02594 | 0.00000 |
| Weighted | 0.00861 | 0.00963 | 0.00923 | 0.00000 | 0.02889 | 0.00000 |
| Vote | 0.01052 | 0.01255 | 0.01426 | 0.00000 | 0.03764 | 0.00000 |
| Reader support | 0.04250 | 0.07505 | 0.11567 | 0.18744 | 0.03771 | 0.00000 |
| Agreement | 0.04250 | 0.07503 | 0.11477 | 0.18744 | 0.03764 | 0.00000 |
| Ridges | 0.00602 | 0.01347 | 0.02760 | 0.00000 | 0.03088 | 0.00952 |

## Where the scores come from

Only 23 of the 36 evaluated interiors contain positive labels. **Crops with hits** counts interiors that reached at least one labelled ink location at four voxels. The denominator includes all eligible interiors, even the blank ones.

| PHerc. | First choice | Ink reached | Blank reached | Crops with hits |
|---|---|---:|---:|---:|
| 9B | Center | 0 | 0 | 0 / 5 |
| 9B | Peak | 0 | 13,347 | 0 / 5 |
| 9B | Weighted | 0 | 12,755 | 0 / 5 |
| 9B | Vote | 0 | 0 | 0 / 5 |
| 9B | Reader support | 3,314 | 87 | 1 / 5 |
| 9B | Agreement | 3,314 | 87 | 1 / 5 |
| 9B | Ridges | 0 | 12,375 | 0 / 5 |
| 500P2 | Center | 0 | 0 | 0 / 19 |
| 500P2 | Peak | 7,724 | 23,127 | 4 / 19 |
| 500P2 | Weighted | 3,092 | 9,010 | 2 / 19 |
| 500P2 | Vote | 3,201 | 3,038 | 1 / 19 |
| 500P2 | Reader support | 3,201 | 886 | 1 / 19 |
| 500P2 | Agreement | 3,201 | 3,038 | 1 / 19 |
| 500P2 | Ridges | 2,694 | 3,609 | 2 / 19 |
| 841 | Center | 1,936 | 1,862 | 1 / 12 |
| 841 | Peak | 0 | 0 | 0 / 12 |
| 841 | Weighted | 0 | 0 | 0 / 12 |
| 841 | Vote | 0 | 0 | 0 / 12 |
| 841 | Reader support | 0 | 0 | 0 / 12 |
| 841 | Agreement | 0 | 0 | 0 / 12 |
| 841 | Ridges | 433 | 5,202 | 1 / 12 |

Reader support and Agreement selected a different candidate from Vote in 11 and 9 crops respectively. Ridges returned a proposal on all 36. A high score can occur on a small, almost entirely positive subset. In particular, 3,314 of the 3,401 locations reached by Agreement on 9B were positive. These figures measure recovery of the designated face and reader ranking on the recovered portion. They cannot establish a transcription or estimate how often a different face actually contains ink.

[CT, model and panel credits](ink-first.md#credits) · [Data terms](../../DATA_SOURCES.md). Public scans and derivatives are CC BY-NC 4.0.
