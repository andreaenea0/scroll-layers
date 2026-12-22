# Same ink reader, two ways to get from CT to scores

**The raw-crop advantage narrows with the same Reader V4 checkpoint.** Mean surface AP is 0.54620 for Ink Cube and 0.53120 for Ink in 3D contrast. The fraction of positives higher at the center than the mean of both ±12 probes is 82.31% versus 77.91%. Both [predeclared criteria](https://github.com/andreaenea0/scroll-layers/blob/d6fdc1f658c01c403f453ff88db69686e3a839cd/recto/winding/ink-panels-v4.md#fixed-comparison) pass. Our V4 run loses on **9B**. It also loses a [separate short-range check](ink-panel-pairs.md) on two of the three panels.

[Reproduce](ink-panels-v4.md#run) · [Full V4 scores](ink-panels-v4.json) · [Original Argus run](ink-panels-results.md) · [HTC682 inputs and results](https://github.com/HTC682/ink-in-3d/blob/e6c80d47f83d19d056ad8aad7da31a146c3afa03/CHECKS.md#native-ink-measurement)

## All three panels

**Ink in 3D plain, Ink in 3D contrast and Ink Cube V4** use the same frozen weights. The last row of each group shows the original Ink Cube with Argus v3. Each pipeline sees only the raw CT inside the crop. We score all 526,496 known cells, including 136,910 positives. Means give each panel equal weight. No setting changes between panels.

| Panel | Pipeline | Surface AP | −12 AP | +12 AP | Center higher | Margin |
|---|---|---:|---:|---:|---:|---:|
| Mean | Ink in 3D plain | 0.53005 | 0.35429 | 0.44023 | 76.45% | 0.05182 |
| Mean | Ink in 3D contrast | 0.53120 | 0.27703 | 0.36162 | 77.91% | 0.05848 |
| Mean | **Ink Cube V4** | 0.54620 | 0.36501 | 0.29785 | 82.31% | 0.07891 |
| Mean | Ink Cube Argus v3 | 0.60895 | 0.34035 | 0.27221 | 88.07% | 0.19846 |
| 9B | Ink in 3D plain | 0.43352 | 0.35124 | 0.67457 | 92.24% | 0.08493 |
| 9B | Ink in 3D contrast | 0.43139 | 0.27717 | 0.47565 | 91.54% | 0.09285 |
| 9B | **Ink Cube V4** | 0.43048 | 0.44088 | 0.30536 | 85.08% | 0.12102 |
| 9B | Ink Cube Argus v3 | 0.38893 | 0.35829 | 0.28665 | 91.48% | 0.20254 |
| 500P2 | Ink in 3D plain | 0.70185 | 0.49817 | 0.44177 | 67.82% | 0.03248 |
| 500P2 | Ink in 3D contrast | 0.68428 | 0.39404 | 0.38864 | 68.85% | 0.03622 |
| 500P2 | **Ink Cube V4** | 0.69701 | 0.44949 | 0.36625 | 76.79% | 0.07240 |
| 500P2 | Ink Cube Argus v3 | 0.78306 | 0.46820 | 0.37843 | 84.08% | 0.16623 |
| 841 | Ink in 3D plain | 0.45478 | 0.21346 | 0.20436 | 69.29% | 0.03806 |
| 841 | Ink in 3D contrast | 0.47793 | 0.15988 | 0.22057 | 73.33% | 0.04637 |
| 841 | **Ink Cube V4** | 0.51111 | 0.20467 | 0.22193 | 85.07% | 0.04332 |
| 841 | Ink Cube Argus v3 | 0.65486 | 0.19456 | 0.15154 | 88.66% | 0.22660 |

Compared to Ink in 3D contrast, Ink Cube V4 wins on both primary measures on PHerc. 500P2 and 841. On 500P2 the plain baseline still has slightly higher AP than Ink Cube V4. On 9B the V4 substitution improves our AP by 4.16 percentage points relative to Argus but loses 6.40 points in center preference. Even on that panel a closer AP is compatible with worse separation of neighboring labels.

## What changes with the weights?

Within Ink Cube, switching from V4 to Argus accounts for a difference of **6.27 AP points** and **5.76 points of center preference** in the three-panel mean. The difference between the two pipelines at fixed V4 weights is only **1.50 AP points** and **4.40 points of center preference** against contrast. Comparing across pipelines leaves several differences including geometry, rendering, intensity scaling, sampling and tiling. The experiment cannot assign this smaller difference to any one component.

All 77 Ink Cube crops contributed 1,714 orientation-specific calls on the required levels. There were 3,812,368 different integer query voxels summed across panels before sampling. The V4 prediction steps took 1,669 seconds total under concurrent CPU workloads, excluding CT loading and panel evaluation. The tests use float predictions with blending on the integer lattice, followed by rounding to bytes before interpolation. The ±12 AP columns use center labels at displaced positions. Margin is the mean center score minus the average of both displaced scores on positives. It is sensitive to score calibration. The tests use published, potentially model-assisted labels. There is no independent truth at the displaced locations.

[Code and credits](ink-panels-v4.md) · [Data terms](../../DATA_SOURCES.md). CC BY-NC 4.0 measurements.
