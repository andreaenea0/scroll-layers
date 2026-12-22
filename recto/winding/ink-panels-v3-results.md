# Reader V3 on the three native panels

With Reader V3, the same axis-free [Ink Cube](ink-cube.md) predictor ranks above **both supplied Ink in 3D fields on each of the three panels**. The gain includes a different checkpoint. In the [matched Reader V4 comparison](ink-panels-v4-results.md) we lost to plain on two of the three panels.

These are the ordinary Reader V3 results from the [direction experiment](ink-face.md). We have used these panels repeatedly. Treat the comparison across readers as exploratory. We used one fixed checkpoint on all 77 crops. The detector sees a raw 256³ crop and receives no scan coordinates or hints. The evaluator selects voxels and samples each field at the public positions.

## Average precision at the supplied surface

| PHerc. | Plain | Contrast | Ink Cube V4 | Ink Cube Argus v3 | Ink Cube Reader V3 |
|---|---:|---:|---:|---:|---:|
| 9B | 0.43352 | 0.43139 | 0.43048 | 0.38893 | **0.49732** |
| 500P2 | 0.70185 | 0.68428 | 0.69701 | **0.78306** | 0.72682 |
| 841 | 0.45478 | 0.47793 | 0.51111 | **0.65486** | 0.65291 |
| Equal mean | 0.53005 | 0.53120 | 0.54620 | 0.60895 | **0.62568** |

All 526,496 marked cells and all 136,910 positive marks count. Both supplied fields use Reader V4. The only gain over Argus is on PHerc. 9B, where Z position itself [strongly predicts the labels](ink-panel-pairs.md#why-look-at-pairs). Exposure to the tissue during reader training is possible. There is no test here of generalization to three unseen scrolls.

## Where the gain stops

For each positive mark, compare the center to the average of both displaced predictions. The margin is the mean difference on these positives. Each displaced AP ranks the original surface labels using scores from a plane shifted by 12 native voxels along the given normals.

| Reader V3 | Center AP | −12 AP | +12 AP | Center higher | Margin |
|---|---:|---:|---:|---:|---:|
| 9B | 0.49732 | 0.49841 | 0.29665 | 90.45% | 0.14379 |
| 500P2 | 0.72682 | 0.44390 | 0.37905 | 78.86% | 0.10332 |
| 841 | 0.65291 | 0.17569 | 0.14038 | 86.92% | 0.13841 |
| Equal mean | 0.62568 | 0.37267 | 0.27203 | 85.41% | 0.12850 |

On 9B, AP is slightly higher at −12 than on the surface. The 90.45% statistic can coexist with this because it compares score levels on positives only. Peak depth and correct sheet assignment remain uncertain.

At four grid steps the method puts ink above the adjacent blank on **92.81%, 77.40%, 70.53%** of pairs in table order, with half credit for ties. All three are higher than both supplied fields at this distance. At eight steps on 9B plain wins. At four steps the mean is 80.24% against [75.60% plain, 74.20% contrast and 81.16% Argus](ink-panel-pairs.md). Perpendicular depth and along-sheet contrast test different properties.

## Repeat

Use the [panel setup](ink-panels.md) and original [Reader V3 weights](ink-depth-v3.md) from Domenico Russo. For the second command, supply the directory from the original Argus run. The `--reader` argument on the pair evaluator labels the second directory in the output.

```sh
python3 -m recto.winding.ink_panels cache --reader-v3 --fetch --weights reader-v3.pth --output ordinary-v3
python3 -m recto.winding.ink_panel_pairs cache ordinary-argus ordinary-v3 --reader v3
```

[Per-panel scores and pair counts](ink-panels-v3.json) · [Original images with Argus](ink-panels-results.md#view-all-three-panels) · [Data terms](../../DATA_SOURCES.md). Credit Angelotti et al., the Vesuvius Challenge and labelling teams, [HTC682](https://github.com/HTC682/ink-in-3d/tree/e6c80d47f83d19d056ad8aad7da31a146c3afa03), Domenico Russo and ruiconte. Measurements CC BY-NC 4.0.
