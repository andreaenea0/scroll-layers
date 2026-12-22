# Which side to read in raw CT?

The [direction rule](ink-face.md) met the [fixed panel criterion](https://github.com/andreaenea0/scroll-layers/blob/149e2575ebf2a71c4e29527671043b052cff0eaf/recto/winding/ink-face.md#full-line-comparison) for both frozen readers. Mean surface average precision (AP) rose **0.62568 → 0.70795** with Reader V3 and **0.60895 → 0.69336** with Argus v3. Both improved on PHerc. 9B and 841. Both lost on 500P2. For distinguishing adjacent strokes the choice is less clear, particularly on 9B.

[Complete metrics](ink-face-panels.json) · [Baseline images](ink-panels-results.md#view-all-three-panels) · [Predictor](ink_cube.py)

## What changes in the detector

Ordinary Ink Cube averages two readings on each virtual sheet. With `--face` it rotates both in the page by 180 degrees and gives the side with stronger spatial variation more weight. The test measures **both changes together**. Each variant uses the same two reader calls per valid sheet and takes only native 256³ uint8 crops. No axis, location, mesh or label enters the prediction. The sign of a local normal does not identify physical recto.

All **526,496** marked cells, including **136,910** positives from [HTC682](https://github.com/HTC682/ink-in-3d/tree/e6c80d47f83d19d056ad8aad7da31a146c3afa03), contribute at the supplied positions. The three panels need 13, 32 and 32 cubes respectively. Same [stride, byte rounding and trilinear readout](ink-panels.md). Each scroll has equal weight in the mean. Plain and contrast are the supplied Reader V4 fields. Comparisons with them include a change of checkpoint. The panels have been used for several experiments and the labels include model assistance. No guarantee of independence from any checkpoint's training data.

### Surface AP

| PHerc. | Plain | Contrast | Argus | Argus face | V3 | V3 face |
|---|---:|---:|---:|---:|---:|---:|
| 9B | 0.43352 | 0.43139 | 0.38893 | 0.59802 | 0.49732 | 0.70931 |
| 500P2 | 0.70185 | 0.68428 | 0.78306 | 0.76804 | 0.72682 | 0.71538 |
| 841 | 0.45478 | 0.47793 | 0.65486 | 0.71401 | 0.65291 | 0.69918 |
| Equal mean | 0.53005 | 0.53120 | 0.60895 | 0.69336 | 0.62568 | 0.70795 |

**The 9B caveat matters.** Simply ranking by smaller Z gives 0.76925 AP on this panel. That control uses coordinates. The detector cannot see them, but the CT may contain correlated spatial trends. The [74-site follow-up](ink-9b-face.md) tests the two Reader V3 settings away from this panel.

### Ink above a blank four grid steps away

Take all marked opposite-label pairs on the same row or column of the reference grid at the given separation. Credit a tie as half a success. The 2,064, 9,580 and 4,720 pairs share locations. See the [earlier analysis](ink-panel-pairs.md) for the full selection rule and the metrics file for five distances.

| PHerc. | Plain | Contrast | Argus | Argus face | V3 | V3 face |
|---|---:|---:|---:|---:|---:|---:|
| 9B | 91.06% | 82.99% | 92.97% | 92.10% | 92.81% | 89.61% |
| 500P2 | 71.59% | 71.69% | 81.44% | 84.01% | 77.40% | 81.05% |
| 841 | 64.14% | 67.93% | 69.08% | 76.41% | 70.53% | 78.85% |
| Equal mean | 75.60% | 74.20% | 81.16% | 84.18% | 80.24% | 83.17% |

### Ink above a blank in the same CT section

A second exploratory control holds rounded native Z fixed. Compare every positive against every negative in its bin. Weight each pair equally within a panel. Only bins with both labels contribute. These pairs can be far apart in XY. There were 902,212 comparisons on 9B, 36,642,602 on 500P2 and 9,612,407 on 841. They share sites and cannot be treated as independent observations. Ranking by rounded Z now gives exactly 50%. The last column uses the negative of the unrounded coordinate.

| PHerc. | Plain | Contrast | Argus | Argus face | V3 | V3 face | −Z |
|---|---:|---:|---:|---:|---:|---:|---:|
| 9B | 89.13% | 90.18% | 90.38% | 91.77% | 90.49% | 88.27% | 50.43% |
| 500P2 | 81.67% | 78.62% | 89.89% | 88.96% | 86.59% | 86.29% | 50.12% |
| 841 | 70.88% | 79.73% | 80.66% | 87.53% | 80.80% | 86.67% | 50.18% |
| Equal mean | 80.56% | 82.84% | 86.98% | 89.42% | 85.96% | 87.08% | 50.25% |

On 9B the Reader V3 variant with the largest AP improvement scores lower in both controls. Restricting the section width to 0.1 voxel gives 93.06% for Argus face on 9B. Both widths are included in the score file. These controls check sensitivity to position. They cannot establish exact depth or human legibility.

### Is the score concentrated at the surface?

Fraction of labelled positives where the center score exceeds the mean of both values displaced by 12 native voxels along the supplied normal.

| PHerc. | Argus | Argus face | V3 | V3 face |
|---|---:|---:|---:|---:|
| 9B | 91.48% | 93.21% | 90.45% | 91.09% |
| 500P2 | 84.08% | 91.77% | 78.86% | 83.45% |
| 841 | 88.66% | 86.94% | 86.92% | 86.53% |
| Equal mean | 88.07% | 90.64% | 85.41% | 87.02% |

Rank the original labels again using only displaced scores. Both new variants have lower AP away from the surface on all three panels. A nearby sheet can still contribute.

| PHerc. | Argus face −12 | Argus face +12 | V3 face −12 | V3 face +12 |
|---|---:|---:|---:|---:|
| 9B | 0.46253 | 0.24752 | 0.51994 | 0.29319 |
| 500P2 | 0.42201 | 0.38870 | 0.36904 | 0.39374 |
| 841 | 0.22196 | 0.14532 | 0.21855 | 0.15534 |
| Equal mean | 0.36884 | 0.26051 | 0.36918 | 0.28076 |

## Repeat

Run [the four panel commands](ink-face.md#run) in fresh output directories. With those outputs, run the [pair](ink_panel_pairs.py) and [section](ink_panel_depth.py) checks.

```sh
python3 -m recto.winding.ink_panel_pairs cache ordinary-argus face-v3 --reader v3-face
python3 -m recto.winding.ink_panel_pairs cache ordinary-argus face-argus --reader argus-face
python3 -m recto.winding.ink_panel_depth cache ordinary-v3 face-v3 ordinary-argus face-argus
```

[Credits and data terms](../../DATA_SOURCES.md). Credit Angelotti et al., the Vesuvius Challenge scanning, annotation and reconstruction teams, HTC682, Domenico Russo and ruiconte. Measurements CC BY-NC 4.0 and original code MIT.
