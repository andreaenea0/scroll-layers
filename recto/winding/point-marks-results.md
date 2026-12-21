# When an extra point changes the choice of sheet

With the same 15 simulated confirmations across six crops, choosing between three surface estimates recovered **458 of 891 ink points within two voxels**. The original one-point trace covered 411 and moving that trace through the new marks covered 448. The corrected tangent plane got more close hits (493) but made 78 large misses beyond eight voxels, against three for the combined fit. The hardest choice is where to trust a plane through a curved layer.

[Fixed method and scoring](https://github.com/andreaenea0/scroll-layers/blob/24327f397c9d7d39e89c3d7d1fdcb0cae1a4f983/recto/winding/point-marks.md) · [Boundary fix made during evaluation](https://github.com/andreaenea0/scroll-layers/blob/382c89b0333fdf9e329f794390952b5f2f7c5b6f/recto/winding/point-marks.md#boundary-correction-during-the-run) · [All measurements](point-marks.json) · [Replay](point-marks.md#follow-up-fixed-on-known-data)

## Six transfer crops

Each scroll has two cubes. Give each scroll equal weight for the percentage in the first column by pooling its two crops. The remaining columns count points and edges across the six crops. All methods use the same 1,924 scored positions including 891 marked ink positions. Each corrected control gets the same extra marks and the same local displacement. For the one-point rows we still exclude positions close to future marks, so the denominators differ from the [original test](point-128-results.md).

| Method | Mean ink ≤2 | Ink ≤2 | Ink ≤4 | Ink >8 | All ≤2 | All >8 | Edges >6 | Longest |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Point Patch from seed | 45.95% | 411 | 747 | 0 | 877 | 25 | 0 | 5.98 |
| Point Patch + marks | 51.27% | 448 | 771 | 0 | 1073 | 2 | 570 | 8.65 |
| One Point joint from seed | 42.97% | 383 | 665 | 54 | 784 | 149 | 1 | 6.01 |
| One Point joint + marks | 49.39% | 432 | 718 | 29 | 1022 | 29 | 436 | 9.53 |
| Tangent plane from seed | 52.36% | 444 | 623 | 97 | 870 | 184 | 0 | 5.62 |
| Tangent plane + marks | 58.57% | 493 | 653 | 78 | 1073 | 135 | 303 | 8.35 |
| Reweighted fit from seed | 45.95% | 411 | 747 | 0 | 877 | 25 | 0 | 5.98 |
| Reweighted fit + marks | 53.81% | 458 | 753 | 3 | 1168 | 6 | 274 | 8.43 |

**The primary comparison passed.** Reweighting before correction scored 53.81%, against 45.95% from the initial patch and 51.27% from the locally corrected patch. The tangent plane with local correction was stronger at two voxels (58.57%). With only cells whose four sides are at most six voxels, the reweighted fit scored 48.70% against 54.54% for the corrected plane. All-support coverage at two voxels rose from 45.62% to 60.59%. A short edge does not establish that the same layer continues.

| Extra confirmations allowed | Crops reaching this number | Patch | Joint | Plane | Reweighted |
|---:|---:|---:|---:|---:|---:|
| 0 | 6 | 45.95% | 42.97% | 52.36% | 45.95% |
| 1 | 6 | 47.97% | 46.25% | 53.30% | 47.21% |
| 2 | 6 | 49.88% | 46.60% | 55.31% | 46.41% |
| 3 | 3 | 51.27% | 49.39% | 58.57% | 53.81% |
| 4 | 0 | 51.27% | 49.39% | 58.57% | 53.81% |

The score can fall after a new mark. The last fit carries forward when no more answers are available. Four requests per cube found 15 eligible non-ink points out of 24. No cube could supply four extra marks. The annotations give a correct height at the chosen point for free. This does not measure a human's accuracy, time or willingness to answer.

## Every case

Counts are ink points within two voxels. All columns from Patch through Reweighted use the available extra confirmations. The last column counts long edges on the reweighted fit. 9B A and B were used for development and are excluded from both tables above.

| Cube | Answered | Ink positions | Original | Patch | Joint | Plane | Reweighted | Edges >6 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 9B A | 2/4 | 47 | 38 | 38 | 39 | 13 | 42 | 0 |
| 9B B | 3/4 | 122 | 85 | 91 | 42 | 78 | 111 | 0 |
| 139 A | 3/4 | 88 | 11 | 24 | 37 | 87 | 84 | 0 |
| 139 B | 3/4 | 127 | 92 | 110 | 59 | 66 | 83 | 200 |
| 500P2 A | 2/4 | 194 | 103 | 103 | 62 | 31 | 106 | 0 |
| 500P2 B | 2/4 | 194 | 87 | 93 | 85 | 120 | 87 | 0 |
| 814 A | 2/4 | 167 | 12 | 24 | 123 | 120 | 26 | 13 |
| 814 B | 3/4 | 121 | 106 | 94 | 66 | 69 | 72 | 61 |

The gain concentrates on 139 A. The combined estimate loses to the original on 139 B and 814 B. On 814 A it still recovers only 26 of 167, against 123 for the corrected joint path. For this reason, keep the original paths available for comparison. The favorable aggregate cannot be used as evidence for automatic acceptance of a route.

The two 9B cases are development examples. We knew the one-point results on the other six when designing the correction. The first run stopped on 139 B after 139 A finished. We corrected a clipped triangle, repeated the first case with identical scores, then completed all cases. These positions are clustered. None of the counts measure reading or distinguish a front face from a neighboring layer by themselves.

The public sample and score credits, MIT code and CC BY-NC 4.0 data terms are [listed with the original benchmark](point-128.md#reproduce). The joint control adapts Zeel Patel's [One Point](one-point-license.md).
