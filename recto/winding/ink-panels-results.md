# Ink from a 256³ CT cube alone

On [HTC682’s three native panels](https://github.com/HTC682/ink-in-3d/blob/e6c80d47f83d19d056ad8aad7da31a146c3afa03/CHECKS.md#native-ink-measurement), **axis-free Ink Cube scored 0.60895 average precision at the reference surface, compared with 0.53120 for Ink in 3D contrast**. The increase was 7.78 percentage points, giving each scroll equal weight. On labelled ink, the center outscored the mean of the two sides 88.07% of the time, up from 77.91%. Both measures improved on PHerc. 500P2 and 841. Both declined on PHerc. 9B.

[Same Reader V4 as HTC682](ink-panels-v4-results.md) · [Short-range pairs](ink-panel-pairs.md) · [Predict on a local cube](ink-panels.md#run-on-a-cube) · [Test fixed before scoring](https://github.com/andreaenea0/scroll-layers/blob/22bae2a660dfb692a6968c45b5ba15d8b17318c6/recto/winding/ink-panels.md#three-panel-test-fixed-before-measuring-ink-cube) · [Reproduce the test](ink-panels.md#three-panel-test-fixed-before-measuring-ink-cube) · [Full precision CSV](ink-panels.csv) · [View all three panels](#view-all-three-panels) · [Reproduce the PNGs](panel-board.md)

## Equal weight per scroll

All 526,496 eligible cells are included. 136,910 are labelled positive. Both predictors take only a 256³ byte CT cube. Stroke locations, surface geometry, normals, scroll axis and scan coordinates are unavailable inside the predictor. Each method uses a fixed grid of overlapping crops. The evaluator selects a region of interest and samples the computed field.

| Panel | Pipeline | Surface AP | −12 AP | +12 AP | Center higher | Margin |
|---|---|---:|---:|---:|---:|---:|
| Mean | Ink in 3D plain | 0.53005 | 0.35429 | 0.44023 | 76.45% | 0.05182 |
| Mean | Ink in 3D contrast | 0.53120 | 0.27703 | 0.36162 | 77.91% | 0.05848 |
| Mean | **Ink Cube, axis-free** | 0.60895 | 0.34035 | 0.27221 | 88.07% | 0.19846 |

AP groups ties and weights precision by the increase in recall. The two side columns compare scores 12 native voxels off the surface against the **center's labels**. The margin is the mean center score minus the average of both side scores, on positives only. This magnitude is sensitive to calibration. The “center higher” measure tests a strict inequality at each positive. Neither side has independent labels in this test. For a different test of nearby surfaces with separate labels, see [OneSheet Duet with axis-guided Ink Cube](ink-duet-results.md).

## All regions, including the loss

| Panel | Pipeline | Surface AP | −12 AP | +12 AP | Center higher | Margin |
|---|---|---:|---:|---:|---:|---:|
| PHerc0009B | Ink in 3D plain | 0.43352 | 0.35124 | 0.67457 | 92.24% | 0.08493 |
| PHerc0009B | Ink in 3D contrast | 0.43139 | 0.27717 | 0.47565 | 91.54% | 0.09285 |
| PHerc0009B | **Ink Cube, axis-free** | 0.38893 | 0.35829 | 0.28665 | 91.48% | 0.20254 |
| PHerc0500P2 | Ink in 3D plain | 0.70185 | 0.49817 | 0.44177 | 67.82% | 0.03248 |
| PHerc0500P2 | Ink in 3D contrast | 0.68428 | 0.39404 | 0.38864 | 68.85% | 0.03622 |
| PHerc0500P2 | **Ink Cube, axis-free** | 0.78306 | 0.46820 | 0.37843 | 84.08% | 0.16623 |
| PHerc0841 | Ink in 3D plain | 0.45478 | 0.21346 | 0.20436 | 69.29% | 0.03806 |
| PHerc0841 | Ink in 3D contrast | 0.47793 | 0.15988 | 0.22057 | 73.33% | 0.04637 |
| PHerc0841 | **Ink Cube, axis-free** | 0.65486 | 0.19456 | 0.15154 | 88.66% | 0.22660 |

PHerc. 9B shows why two measures are needed. A high center-to-side contrast on positives coexists with weak ranking against blank cells. Ink in 3D plain actually ranks the center labels better at +12 voxels than on the surface. These observations cannot distinguish registration errors, actual neighboring ink, label issues or mistakes by the detectors.

## View all three panels

The left column is the published reference. The middle shows Ink in 3D contrast and the right shows axis-free Ink Cube. Every labelled cell is shown at native panel resolution on the same gray scale. Blue marks unscored cells. The references include pseudo-labels.

### PHerc. 841

![PHerc. 841 on 174,080 cells. Surface AP rises from 0.47793 to 0.65486.](panels/PHerc0841.png)

### PHerc. 500P2

![PHerc. 500P2 on 294,912 cells. Surface AP rises from 0.68428 to 0.78306.](panels/PHerc0500P2.png)

### PHerc. 9B

![PHerc. 9B on 57,504 cells. Surface AP falls from 0.43139 to 0.38893.](panels/PHerc0009B.png)

[Angelotti et al., Vesuvius Challenge](https://scrollprize.org/data#how-to-cite) and [HTC682, Ink in 3D](https://github.com/HTC682/ink-in-3d/tree/e6c80d47f83d19d056ad8aad7da31a146c3afa03). Scroll Layers added the axis-free predictions, recomputed AP and rendered the aligned grids. All three PNGs use [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). [Sources, credits and rendering instructions](panel-board.md).

## Are gains confined to differences between distant regions?

After the primary test we also compared AP **within** nonoverlapping blocks of the surface panels. Start at panel cell (0,0), use at least 256 known cells and at least 32 examples of each class in a block. This excludes many homogeneous regions, including possible false positives. It changes the question to local ranking within mixed blocks. No predictor was changed or reselected.

| Scroll | Block side | Cells retained | Ink in 3D contrast | Ink Cube | Blocks with higher AP |
|---|---:|---:|---:|---:|---:|
| PHerc0009B | 32 | 14,336 | 0.87068 | 0.92730 | 13/14 |
| PHerc0009B | 64 | 32,768 | 0.83789 | 0.86103 | 5/8 |
| PHerc0500P2 | 32 | 62,464 | 0.75965 | 0.82944 | 42/61 |
| PHerc0500P2 | 64 | 139,264 | 0.73700 | 0.83590 | 22/34 |
| PHerc0841 | 32 | 29,696 | 0.70798 | 0.73290 | 15/29 |
| PHerc0841 | 64 | 63,488 | 0.68391 | 0.71801 | 8/18 |

Each retained block contributes equally. The mean is higher for Ink Cube in all six rows. Only 8 of 18 large PHerc. 841 blocks favor it. On PHerc. 9B the local comparison reverses the full-panel loss. Only 14,336 of 57,504 cells enter the 32-cell breakdown on that scroll. Neighbors are correlated and the two block sizes reuse the same data. The full-panel result takes priority.

For a local repeat, add `--output predicted` to the [three-panel command](ink-panels.md#three-panel-test-fixed-before-measuring-ink-cube), then run `python3 -m recto.winding.ink_panel_blocks cache predicted`.

## What was measured

- We used the original plain and contrast fields from HTC682, who used Reader V4. The AP and depth results reproduce the authors' reported values at their printed precision. We used the unchanged [axis-free code](https://github.com/andreaenea0/scroll-layers/blob/22bae2a660dfb692a6968c45b5ba15d8b17318c6/recto/winding/ink_cube.py) with Argus v3, keeping each crop's predictions for resumption. All 77 crops contributed, with 1,714 orientation-specific reader calls covering the needed levels. We blended 3,812,368 integer voxel scores, rounded to bytes and sampled the three planes at all 534,528 locations before applying the mask.
- These are pipeline comparisons with different readers, geometry and tiling. The benchmark supports a gain on these panels. It cannot attribute the difference solely to surface reconstruction. No new model was fitted. The panels were published before the test and the labels include pseudo-labels. Training overlap is possible on 9B and 500P2. We previously used PHerc. 841 w00 during development.
- [Inputs, data creators, credits and original licenses](ink-panels.md#credits-and-scope). In particular, credit HTC682 for extracting and evaluating these panels, and the Vesuvius Challenge for the scans and annotations. Derived numerical comparisons are [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/).
