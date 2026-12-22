# Does ink outrank a nearby blank on the same panel?

**Argus v3 with Ink Cube leads at all five distances averaged over three panels.** At four grid steps it wins 81.16% of local comparisons versus 75.60% for Ink in 3D plain and 74.20% for contrast. With the same Reader V4 as the other pipelines, Ink Cube drops to 71.20%. Both the original 9B loss and this short-range V4 loss matter.

This is an exploratory check prompted by the [surface AP results](ink-panels-results.md). We compared the first three pipelines and both signs of Z while the [matched V4 run](ink-panels-v4-results.md) was in progress. Do not treat it as a new independent test.

## Why look at pairs?

On PHerc. 9B, **ranking smaller native Z higher gives 0.76925 AP and 0.94462 AUC**. In other words, lower native Z predicts ink surprisingly well in this box. A spatial trend can dominate the whole-panel ranking. This does not establish a label error. HTC682 separately [measured an offset in this panel](https://github.com/HTC682/ink-in-3d/blob/e6c80d47f83d19d056ad8aad7da31a146c3afa03/CHECKS.md#native-ink-measurement). We keep its published geometry unchanged. The two coordinate rows show what can happen without CT input. Neither is used by a reader.

At each stated offset, take every pair on a common row or column of the published grid separated by exactly that offset. Both must be marked known and have different labels. Give one point for a higher center score on the ink, half for a tie, zero otherwise. Equally weight all eligible pairs within each panel, then average the three panel means. Pairs share cells and are correlated. There is no statistical independence assumption. [All counts and scores](ink-panel-pairs.json) · [Evaluator](ink_panel_pairs.py)

## Correct order, percent

| Panel | Pipeline or control | 4 steps | 8 | 16 | 32 | 64 |
|---|---|---:|---:|---:|---:|---:|
| 9B | Ink in 3D plain | 91.06 | 92.50 | 93.75 | 95.00 | 87.70 |
| 9B | Ink in 3D contrast | 82.99 | 83.24 | 83.50 | 90.24 | 86.71 |
| 9B | **Ink Cube V4** | 74.52 | 74.27 | 76.95 | 85.62 | 83.58 |
| 9B | Ink Cube Argus v3 | 92.97 | 95.43 | 95.10 | 95.41 | 88.05 |
| 9B | Increasing Z | 38.08 | 36.25 | 28.47 | 22.30 | 15.56 |
| 9B | Decreasing Z | 61.92 | 63.75 | 71.53 | 77.70 | 84.44 |
| 500P2 | Ink in 3D plain | 71.59 | 73.11 | 75.29 | 77.31 | 78.27 |
| 500P2 | Ink in 3D contrast | 71.69 | 73.06 | 75.30 | 77.39 | 77.07 |
| 500P2 | **Ink Cube V4** | 76.42 | 77.24 | 78.70 | 80.49 | 84.44 |
| 500P2 | Ink Cube Argus v3 | 81.44 | 81.52 | 82.23 | 85.97 | 87.61 |
| 500P2 | Increasing Z | 59.40 | 59.57 | 59.96 | 61.10 | 61.57 |
| 500P2 | Decreasing Z | 40.60 | 40.43 | 40.04 | 38.90 | 38.43 |
| 841 | Ink in 3D plain | 64.14 | 65.78 | 69.36 | 72.17 | 70.97 |
| 841 | Ink in 3D contrast | 67.93 | 70.71 | 73.70 | 76.18 | 73.97 |
| 841 | **Ink Cube V4** | 62.66 | 61.55 | 61.26 | 64.32 | 70.00 |
| 841 | Ink Cube Argus v3 | 69.08 | 69.64 | 71.46 | 72.86 | 76.45 |
| 841 | Increasing Z | 35.53 | 35.28 | 34.81 | 33.53 | 30.85 |
| 841 | Decreasing Z | 64.47 | 64.72 | 65.19 | 66.47 | 69.15 |
| Mean | Ink in 3D plain | 75.60 | 77.13 | 79.47 | 81.50 | 78.98 |
| Mean | Ink in 3D contrast | 74.20 | 75.67 | 77.50 | 81.27 | 79.25 |
| Mean | **Ink Cube V4** | 71.20 | 71.02 | 72.30 | 76.81 | 79.34 |
| Mean | Ink Cube Argus v3 | 81.16 | 82.20 | 82.93 | 84.75 | 84.04 |
| Mean | Increasing Z | 44.34 | 43.70 | 41.08 | 38.98 | 35.99 |
| Mean | Decreasing Z | 55.66 | 56.30 | 58.92 | 61.02 | 64.01 |

At four steps the original Ink Cube leads on each panel. On 841, contrast beats it at 8, 16 and 32. On 9B it leads at every distance despite losing whole-panel AP. Reader V4 with our pipeline loses to both supplied fields at all five distances on 9B and 841, and beats both on 500P2. These rankings describe short-range discrimination on a sheet. For different sheets with separate endpoint labels see [Duet](ink-duet-results.md). For other regions of 9B see [the 74-site experiment](ink-9b.md).

## Counts and physical separation

| Panel | Grid steps | Pairs | Median 3D distance in native voxels |
|---|---:|---:|---:|
| 9B | 4 | 2,064 | 4.55 |
| 9B | 8 | 3,992 | 9.09 |
| 9B | 16 | 7,120 | 18.16 |
| 9B | 32 | 12,631 | 36.29 |
| 9B | 64 | 21,466 | 72.46 |
| 500P2 | 4 | 9,580 | 3.81 |
| 500P2 | 8 | 19,068 | 7.61 |
| 500P2 | 16 | 37,676 | 15.22 |
| 500P2 | 32 | 72,531 | 30.39 |
| 500P2 | 64 | 128,312 | 60.59 |
| 841 | 4 | 4,720 | 4.12 |
| 841 | 8 | 9,354 | 8.24 |
| 841 | 16 | 18,382 | 16.46 |
| 841 | 32 | 35,151 | 32.85 |
| 841 | 64 | 61,422 | 65.39 |

## Run

After the [original](ink-panels.md) and [Reader V4](ink-panels-v4.md) runs, give the two directories that contain the `PHerc*.npy` predictions.

```sh
python3 -m recto.winding.ink_panel_pairs cache original matched-v4/bf16
```

[HTC682](https://github.com/HTC682/ink-in-3d/tree/e6c80d47f83d19d056ad8aad7da31a146c3afa03) provided the panel data and the plain and contrast scores. Credit to the Vesuvius Challenge teams, Domenico Russo and ruiconte. [Data terms](../../DATA_SOURCES.md). Code MIT, derived measurements CC BY-NC 4.0.
