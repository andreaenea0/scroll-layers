# Compare the three complete ink panels locally

[View the three complete panels](ink-panels-results.md#view-all-three-panels) · [841](panels/PHerc0841.png) · [500P2](panels/PHerc0500P2.png) · [9B](panels/PHerc0009B.png)

The script uses two files per panel. The `.npz` files are HTC682's registered samples at [revision e6c80d4](https://github.com/HTC682/ink-in-3d/tree/e6c80d47f83d19d056ad8aad7da31a146c3afa03). The matching `.npy` files are the local output of [ink_panels.py](ink_panels.py). Keep the original names `PHerc0500P2`, `PHerc0841` and `PHerc0009B` with these extensions. The program checks the original archive hashes and uses all three panels.

Run from the repository root using Python 3.11+ and NumPy. Only the final rendering requires Pillow 10.1 or later. No command in the comparison tool downloads anything or runs a model.

```sh
python3 -m recto.winding.test_panel_board
python3 -m recto.winding.panel_board cache/panels predicted --check-only
python3 -m recto.winding.panel_board cache/panels predicted comparison
```

`comparison` must be a new directory. It receives one PNG per scroll, a numerical `provenance.json` with checksums, and `CREDITS.txt`. Add `--scale 2` for exactly two display pixels per cell along each axis on all three sheets. The default is one. The charts preserve row order and cell aspect ratio. They do not imply identical physical voxel pitch across scans.

We repeated inference on a local CPU for every panel and rendered all three boards. All five metrics per method passed the default tolerance. The largest absolute change for Ink Cube was below 2 × 10⁻¹⁶. The PNGs were decoded again and their embedded measurements matched the saved report. The three linked PNGs are the complete comparisons. We checked all three embedded reports and every displayed panel pixel against the scored arrays. Your own rerun stays local.

## Reuse the evaluator's existing scores

Check for saved files first. The evaluator's existing `--output` switch saves the full three-plane floating point array immediately after gathering the predictions. If only one panel is missing, use the evaluator's prepared model environment and local cache to compute just that panel, then point `--reuse` at its new directory. The following example assumes the other two arrays are already in `predicted`.

```sh
python3 -m recto.winding.ink_panels cache --weights cache/argus-v3.pth --only PHerc0009B --output extra
python3 -m recto.winding.panel_board cache/panels predicted comparison --reuse extra
```

To compute all three from scratch, follow the [installation and input instructions](ink-panels.md#three-panel-test-fixed-before-measuring-ink-cube) and run the following command first.

```sh
python3 -m recto.winding.ink_panels cache --fetch --weights cache/argus-v3.pth --output predicted
```

 The evaluator needs the [Ink Cube environment](ink-cube.md), the existing weights and cached CT blocks. Do not rerun HTC682's predictor. Their contrast scores are already in the archives. Aggregate AP values or a figure cannot replace missing per-cell predictions.

## Display and validation

Each board presents the reference labels, Ink in 3D contrast and axis-free Ink Cube at the same coordinates. The two score maps use plane zero. This is the trilinear sample at the cell center after integer-lattice blending and byte quantization. No second interpolation is applied. Black denotes 1, white denotes 0 and pale blue marks cells outside `known` in all three columns. No per-panel stretching, cropping, smoothing or threshold selection is applied.

AP is computed from the floating point samples before display quantization, grouping ties. The tool also checks both side APs, the center comparison and the signed margin on positives against [ink-panels.csv](ink-panels.csv). A difference greater than 0.000005 normally stops the run. Use `--allow-rerun` only after verifying a legitimate change in Ink Cube inference. Affected boards will be marked as local reruns with their actual AP. This option cannot bypass archive, geometry, coverage or contrast checks. Matching aggregate scores cannot prove pixelwise identity.

The full-panel comparison includes the loss on PHerc. 9B. Both predictors can respond to nearby layers. Registration uncertainty, pseudo-labels and training overlap limit interpretation. [Evaluation and limitations](ink-panels-results.md).

## Attribution and reuse

Original code is MIT. Source panels and derived measurements are [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). See [HTC682's sources and changes](https://github.com/HTC682/ink-in-3d/blob/e6c80d47f83d19d056ad8aad7da31a146c3afa03/SOURCES.md) and [Vesuvius Challenge terms](https://scrollprize.org/data#how-to-cite). Credit Angelotti et al., *Vesuvius Challenge – CT Scans of Herculaneum Papyri*, and HTC682 for extraction, registration, aggregation, masking, normal estimation, sampling and evaluation. Scroll Layers adds the axis-free samples, recomputes metrics and maps corresponding cells to the common scale. The full creator list, model credits, changes and license are embedded in each PNG and repeated in `CREDITS.txt`. Keep that attribution with any permitted use.
