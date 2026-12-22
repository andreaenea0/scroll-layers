# From one XYZ point to ink on the proposed sheet

The direction-aware **Reader V3** reached **0.71272** mean adjusted average precision on the [one-mark surfaces](ink-phase-results.md). On those exact grids V3 with equal weights scored **0.58294** and V4 with equal weights scored **0.55106**. The first comparison holds the checkpoint and geometry fixed. The face rule changes both the page orientation and the weights for the two directions.

[Use your own patch](#read-a-saved-patch) · [Frozen decision](https://github.com/andreaenea0/scroll-layers/blob/5c23af2765f84f5ba6fd0b8126373a6c5bafb13f/recto/winding/read-one.md) · [Full results](read-one-results.json) · [Code](read_one.py)

## Read a saved patch

Make a CT stack using [the scan URL and XYZ command](ink-phase.md#open-a-patch-from-a-vc3d-scan-url) and the [CPU setup](hunt-demo.md#install). Omit `--v4` if you want to run only this reader. The following loads the frozen checkpoint, verifies the Villa files and produces a float32 TIFF on the same pixel lattice as `surface.tif`.

```sh
python3 -m recto.winding.read_one review-841 v3-841.tif --cache cache --fetch
```

Read the score map together with `valid.tif`. Pixels outside it are stored as zero. Each score is a detector output, with no attempt to infer text. Check the stack for a neighboring layer before accepting a stroke. For an existing cached installation, omit `--fetch`. Use `--plain` for the older equal-weight view. `--reader v4` and `--reader argus` select the other checkpoints.

A local offline run on the 211 example took 20.35 s including startup and loading weights. It produced 50,905 supported scores in a 289 × 285 array on one CPU reader thread. The measurements below use the original full panels and marks, which differ from these smaller, centered application examples.

## Results

All three fixed conditions passed. V3 face beat V4 equal on 9B and 841, and lost on **500P2**. The mean adjusted AP exceeded both 0.65248 from three-mark Ink Slope with V4 and V3 equal on the same one-mark surfaces. The first comparison changes model, geometry and mark count. [Additional control](#additional-control-with-the-same-reader-at-every-mark-count) holds the model fixed.

| Readout | 9B | 500P2 | 841 | Mean adjusted AP | Conditional AP | Correct / all pairs | Correct / reached pairs |
|---|---:|---:|---:|---:|---:|---:|---:|
| V3 face | 0.83225 | 0.62017 | 0.68575 | 0.71272 | 0.77340 | 79.40% | 88.26% |
| V3 equal | 0.46415 | 0.60315 | 0.68152 | 0.58294 | 0.63983 | 76.37% | 84.78% |
| V4 equal | 0.44357 | 0.63232 | 0.57727 | 0.55106 | 0.60662 | 68.44% | 76.30% |
| V4 face | 0.51114 | 0.67592 | 0.63523 | 0.60743 | 0.66759 | 71.01% | 79.17% |
| Argus equal | 0.42358 | 0.62019 | 0.67687 | 0.57355 | 0.63099 | 77.00% | 85.39% |
| Argus face | 0.81251 | 0.62483 | 0.67805 | 0.70513 | 0.76572 | 76.76% | 85.28% |
| Mean of three face scores | 0.64973 | 0.66599 | 0.69018 | 0.66863 | 0.73074 | 79.28% | 88.21% |

The first three columns are adjusted AP. All remaining columns give each panel one third of the weight. The detector sees the same 18 CT planes for every variant. Of **522,481** eligible sites, **448,034** lay on valid material within four voxels, including **120,010** of 135,310 positives. Conditional AP includes reached sites only. Adjusted AP multiplies it by the fraction of labelled ink reached, separately on each scroll. The masks and CT stack hashes matched across all methods.

**Most of the gain comes from 9B.** On that panel V3 face rose by 0.36810 in adjusted AP, but correct pair assignments dropped from 1,848 to 1,844 out of 1,968 reached pairs. Spatial trends can inflate AP on 9B. On 500P2 and 841 the changes in AP over V3 equal were +0.01702 and +0.00423. V3 face improved the within-panel pair score on both. Across the three panels, 13,973 of 16,193 opposite-label pairs were reached. The direction-aware V3 scored 12,211.5 pooled correct assignments against 11,686 for V3 equal. The table uses panel means, so its percentages differ from the pooled fractions.

These surfaces were chosen using only CT, one simulated geometric mark per panel and M7 where available. These panels have seen extensive development. The weak results from the [mark stability trial](ink-cycle.md#results-at-16-other-locations) still apply. A better reader cannot correct the geometry of a different layer.

## Reproduce the comparison

Use the CPU setup above. Checks include parity with the original face rule on a synthetic patch, a seam across four tiles, missing pixels, and opposite-label pairs with ties. V3 and Argus use the original CPU bfloat16 path. To accommodate arbitrary patch sizes, each view receives zero padding at the bottom and right to a multiple of 32. The output is cropped before calculating spatial spread. V4 uses its original normalization and float32.

```sh
python3 -m unittest recto.winding.test_read_one
python3 -m recto.winding.ink_setup cache/villa-reader
export PYTHONPATH="$PWD/cache/villa-reader:$PWD"
for name in PHerc0009B PHerc0500P2 PHerc0841
do
  python3 -m recto.winding.read_one_testbed "$name" "$name-one.json" --cache cache --fetch
  python3 -m recto.winding.read_one_slope "$name" "$name-slope" --cache cache --fetch
done
```

[One-mark runner](read_one_testbed.py) · [Same-reader control](read_one_slope.py) · [Offline tests](test_read_one.py) · [HTC682 contributor credits](https://github.com/HTC682/ink-in-3d/blob/e6c80d47f83d19d056ad8aad7da31a146c3afa03/SOURCES.md). Credit to the Vesuvius Challenge, the scanning and annotation teams, Domenico Russo for Reader V3 and V4, and ruiconte for Argus v3. See [model and data sources](../../DATA_SOURCES.md).

## Original plan

The [one-mark phase correction](ink-phase-results.md) substantially increased the area within reach. Its mean adjusted average precision **0.55106** still fell short of Ink Slope with three marks (**0.65248**) and six marks (**0.56797**). In particular the 9B run reached nearly 98% of labelled ink while ranking poorly. We want the area **and** a usable signal.

## Comparison fixed before scoring these readouts

Keep the original three fitted surfaces, one simulated mark and the 36 CT tiles from [the one-mark experiment](ink-phase.md#locked-transfer-and-comparison). Use unshifted marks, M7 on 841 and 500P2, CT only on 9B. No stability adjustment. The same 522,481 eligible vertices and the same distance at most four voxels apply to all readouts. Missed ink is still charged. All three panels are known, including [earlier raw-volume face tests](ink-face-panels.md). This comparison tests a change to the reader on a **predicted** grid, where the normal and local depth can both be wrong.

* **Primary readout.** Apply [Reader V3](https://huggingface.co/domenicor046/reader-v3) with the existing [face rule](ink-face.md) to the estimated sheet. Use the same 18 CT planes, 256-square output tiles and 64 pixels of context as the earlier Reader V4 pass. Read both faces after a half-turn in the page and weight them by spatial variation in each tile. Use CPU bfloat16 inference and one thread.
* **Controls.** Run each of V3, [Argus v3](https://huggingface.co/ruiconte/argus-v3) and [Reader V4](https://huggingface.co/domenicor046/reader-v4) both ways, using the original orientation and equal face weights, then the half-turn and direction rule. V4 stays float32. Report a secondary equal average of the three direction-aware scores. No tuning of weights or score-dependent mask. A comparison that changes the checkpoint cannot attribute the gain to geometry or face selection alone.
* **Criterion.** Require the primary readout to beat V4 with equal weights on at least two panels, exceed **0.65248** adjusted AP in equal-panel mean, and improve mean adjusted AP over V3 in the original orientation. These three conditions are joint. Also report conditional AP and opposite-label pairs four reference steps apart on either axis. Count ties as half credit. Report pair performance both on reached pairs and over all eligible pairs with zero credit for a missed endpoint.
* **Input firewall.** All predictions are made at the locations of the reconstructed sheet before consulting the supplied reference correspondences. The mark and the tile layout are derived from public geometry as before. No reference coordinates or labels are supplied to the reader, and no new training takes place. Overlap with training data of the frozen models is unknown.

Sources and licenses are listed with [the input panels](ink-panels.md) and [the models](../../DATA_SOURCES.md). Original code under MIT, derived measurements under CC BY-NC 4.0. No images, weights, grids or new readings distributed.

## Additional control with the same reader at every mark count

The V3 primary result on the three fixed one-mark phase grids is known (**0.71272** mean adjusted AP). The older 1, 3, 6 and 12 mark Ink Slope baselines used V4 with equal weights. We will apply the same direction-aware **Reader V3** to every baseline too, before changing any solver. Use the original nested selection, CT tensors, geometry and evaluation, all three panels and the same CPU readout as above. Require identical reach counts to the earlier grids. Compare with every mark count separately. Claim an improvement against all mark counts only if both mean adjusted AP and mean fraction of correctly ordered eligible four-step pairs, counting missing endpoints as failures, exceed every one of those baselines. Show every loss and ties.

This is a test of the combined workflow with the reader held fixed. Only the phase pipeline has access to registered M7 on 841 and 500P2. Grid differences and the use of M7 both contribute.

### Result with V3 face held fixed

**The joint comparison failed.** One-mark Phase won on correctly ordered pairs over all eligible pairs. It lost on adjusted AP to the 3-, 6- and 12-mark grids. The same [reader](read_one.py) was used on all 15 grids. Both the total and the positive reach counts matched the earlier comparisons on every grid.

| Geometry × marks | 9B | 500P2 | 841 | Mean adjusted AP | Conditional AP | Correct / all pairs | Correct / reached pairs |
|---|---:|---:|---:|---:|---:|---:|---:|
| Slope × 1 | 0.27534 | 0.36904 | 0.57300 | 0.40579 | 0.86596 | 37.20% | 88.69% |
| Slope × 3 | 0.81647 | 0.74124 | 0.63373 | 0.73048 | 0.87838 | 60.88% | 86.66% |
| Slope × 6 | 0.88199 | 0.72701 | 0.63198 | 0.74699 | 0.83973 | 72.54% | 86.89% |
| Slope × 12 | 0.85772 | 0.70895 | 0.63641 | 0.73436 | 0.81955 | 75.72% | 88.69% |
| Phase × 1 | 0.83225 | 0.62017 | 0.68575 | 0.71272 | 0.77340 | 79.40% | 88.26% |

* At one point, Phase more than doubles the mean eligible pair score and increases mean adjusted AP from 0.40579 to 0.71272. On 841, it has higher adjusted AP than all tested mark counts. On 9B it loses to six and twelve. On 500P2 it loses to all three multi-point controls.
* Relative to six points, mean labelled ink coverage is **91.83% vs 88.60%** and the mean largest continuous area is **12.625 vs 11.002 mm²**. The six-point method has higher conditional AP on the material it reaches. AP leaves unreached blank sites out of the ranking, while the all-pairs score charges for either missing endpoint.
* The same-mark comparison is the closest test of the phase correction. The multi-mark rows are different operating points. Users can supply extra points where the phase choice seems doubtful.

[All control scores](read-one-slope.json) · [Decision before reading the other twelve grids](https://github.com/andreaenea0/scroll-layers/blob/f44d7d146795d13ca414f4cc6610a0acfe80cd28/recto/winding/read-one.md#additional-control-with-the-same-reader-at-every-mark-count).
