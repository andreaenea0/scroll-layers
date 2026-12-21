# Ink Cube when the scroll axis is unknown

A single **256³ array of native uint8 CT values** is enough. There is no umbilicus file, global location, seed, mask, surface or trained orientation classifier in the predictor. Use this mode to inspect an unplaced crop. The labels below test three specific scroll regions. They do not establish accuracy on detached fragments.

[Results on 526,496 cells](ink-panels-results.md) · [All three panels and the local check](ink-panels-results.md#all-regions-including-the-loss)

## Run on a cube

Use the [CPU setup and pinned weights](ink-cube.md#quick-check-on-pherc-841). From the repository root:

```sh
python3 -m recto.winding.ink_cube cube.npy scores.npy --axis-free \
  --weights cache/argus-v3.pth --fetch-weights
```

This returns a 256³ float32 field on the input lattice in Z,Y,X order. To make a local OME-Zarr file and a point collection instead, pass the coordinates of the first voxel and the native voxel pitch for the output metadata. Example for an unplaced crop with a 9.366 μm pitch:

```sh
python3 -m recto.winding.ink_volume review --cube cube.npy --axis-free \
  --origin 0 0 0 --pitch 9.366 --weights cache/argus-v3.pth
```

For a known volume, use its actual origin before [showing an overlay in VC3D](ink-cube.md#show-the-score-over-the-original-ct-in-vc3d). Keep the original `--radial DY DX` option for the one-sided reader if the axis is known. Each orientation of the new method costs one reader pass per level.

## What changes

The [geometry](ink_field.py) still integrates a 3D field of local normals into a family of curved surfaces every four voxels. Without an outside hint, orient the dominant direction so its largest component is positive. Skip the radial correction. Use the scan's z axis to orient the page unless the absolute z component exceeds 0.99, then use y. The sign fixes the chart, without deciding which side is recto.

At each level, sample the union of both 17-plane inputs, 18 planes at offsets +8.5 through −8.5. The first call uses +7.5 through −8.5. The second uses −7.5 through +8.5, reflecting the horizontal axis too. Undo the reflection and take the arithmetic mean of the two [Argus v3](https://huggingface.co/ruiconte/argus-v3/tree/dc8eaad65adda3722a8c57d93fb5cb98811e845b) probabilities before interpolating between levels. Reversing the original 17 channels alone would shift the center by one voxel. Both orientations may respond to the same signal. A high score calls for CT inspection before assigning a physical side.

## Three-panel test fixed before measuring Ink Cube

Use [HTC682's Ink in 3D](https://github.com/HTC682/ink-in-3d/tree/e6c80d47f83d19d056ad8aad7da31a146c3afa03) at the linked revision. The comparison method uses Reader V4. The upstream [panel selection and data](https://github.com/HTC682/ink-in-3d/blob/e6c80d47f83d19d056ad8aad7da31a146c3afa03/SOURCES.md) and [earlier measurements](https://github.com/HTC682/ink-in-3d/blob/e6c80d47f83d19d056ad8aad7da31a146c3afa03/CHECKS.md#native-ink-measurement) were public and inspected before this test. Only this two-sided variant will enter. No model fitting, panel-specific thresholds or selection among our variants.

| Scroll | Cells | Positive | Crops | Integer voxels queried |
|---|---:|---:|---:|---:|
| PHerc. 9B | 57,504 | 17,650 | 13 | 581,405 |
| PHerc. 500P2 | 294,912 | 84,308 | 32 | 1,836,148 |
| PHerc. 841 | 174,080 | 34,952 | 32 | 1,394,815 |

Use every labelled cell. The main measure is per-panel **surface average precision**, averaged with equal weight per scroll. The second is the fraction of labelled positive cells with a center score strictly higher than the mean of the scores 12 native voxels to either side. Report both side APs using the center labels and mean signed margin on positives. A clear win requires higher means on both measures than the published contrast variant and higher center AP in at least two panels. Include the plain method and all losses. Off-surface probes have no independent ink labels. [Duet](ink-duet-results.md) tests labelled pairs for the original axis-guided method.

[Our evaluator](ink_panels.py) computes every trilinear corner needed by any of the three query locations, even for cells outside the mask. Only the evaluator sees the panel geometry. It uses a fixed global lattice with stride 192, applies a 0.001 floor to the product of the three tent weights, blends at integer voxels, rounds to uint8 and then samples the three XYZ locations by trilinear interpolation, as in the other project's [resampler](https://github.com/HTC682/ink-in-3d/blob/e6c80d47f83d19d056ad8aad7da31a146c3afa03/resample.py). HTC682 uses stride 96. Checkpoints, renderings, tiling and context differ. This is a pipeline comparison. A synthetic byte ramp matched dense resampling at all 1,603,584 coordinates across the three boxes.

```sh
python3 -m recto.winding.ink_panels cache --fetch --weights cache/argus-v3.pth
```

Use `--only PHerc0009B` for the shortest run. Remove `--fetch` for an offline repeat. Optional `--output DIR` saves the three score planes per panel locally for verification. The [author](https://huggingface.co/ruiconte/argus-v3/blob/dc8eaad65adda3722a8c57d93fb5cb98811e845b/README.md) excludes PHerc. 841 from training and selection. There is no equivalent exclusion here for PHerc. 9B or 500P2. We previously used other public tests on these scrolls, including PHerc. 841 w00 for development. This is not a blind test. Some labels are pseudo-labels and nearby cells are correlated.

## Credits and scope

CT and annotations from Giorgio Angelotti, Stephen Parsons, Sean Johnson, Elian Rafael Dal Prà, Johannes Rudolph, Paul Tafforeau, Alessandro Mirone, Paul Henderson, Hendrik Schilling, Forrest McDonald, David Josey, Youssef Nader, C. Seth Parker and W. Brent Seales, *Vesuvius Challenge – CT Scans of Herculaneum Papyri*. Credit HTC682 for extracting, registering, masking, resampling, scoring and releasing the three panels and the two comparison fields. We sample another predictor at those locations and compare numerical results. The [data terms](https://scrollprize.org/data#how-to-cite) and [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/) apply to these research data and derived measurements. The MIT license covers our original software. No scan, annotation, prediction array or text is distributed here.
