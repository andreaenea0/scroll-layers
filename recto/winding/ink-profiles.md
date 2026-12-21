# Cross-scroll check and depth profiles

Run the [same crop model](https://github.com/andreaenea0/scroll-layers/tree/bc7490420bf862246499c45a780e8ea6e2ee2755/recto/winding) at a second voxel pitch and measure how much of the predicted pattern persists far from the reference sheet. This plan fixes the PHerc. 1447 evaluation before computing any model scores on the new windows. We previously used this scroll for geometry and other reader experiments. The check tests transfer of this estimator to another acquisition. It is a public benchmark, and both the labels and competitors' scores were already visible.

## Two inputs for prediction

1. A 256³ crop of the raw masked volume, acquired at 8.640 μm for PHerc. 1447 and 9.366 μm for PHerc. 841.
2. The outward direction in the transverse plane calculated from the public umbilicus.

Every setting, including the four-unit step in the integrated field, stays fixed in voxel coordinates. Neither the pitch nor the segment identity is passed to the predictor. The evaluator uses pitch to define the distances it queries.

## Two evaluation protocols

**PHerc. 841.** Keep the [60,213 positions](ink-cube.md#fixed-evaluation) and both AUCs unchanged. Use all nine offsets from −4 to +4 voxels for the band. The three segments have one development and two subsequent cases.

**PHerc. 1447.** Use the [public Bridge selection](https://github.com/ericnyt/vesuvius-3d-recto-stos/blob/c322b77e830dde5fef8e264a37d8a7601706ea9f/src/recto_stos/bridge_distill_3d.py) for w058 and w060 and its [±28 μm, seven-sample evaluation](https://github.com/ericnyt/vesuvius-3d-recto-stos/blob/c322b77e830dde5fef8e264a37d8a7601706ea9f/src/recto_stos/eval_benchmark.py). On each winding, use the three 512 × 512 tiles with the highest score of minority count plus 5% of all eligible labels. Require 256 samples, at least 32 per class, certainty mask ≥100 and a valid interpolating mesh quad. Ink is a label value of at least 128. Use the same centered grid mapping, row-major order per tile, integer stride and cap of 20,000 per winding as the public selection code.

| Winding | Starts in row, column order | Samples | Ink |
|---|---|---:|---:|
| w058 | (3072, 1536), (3072, 2048), (3072, 1024) | 20,000 | 8,405 |
| w060 | (1536, 3072), (1536, 3584), (3072, 1536) | 20,000 | 7,306 |

Keep every selected point, including zeros. Report ROC AUC and AP at the reference point and the maximum within the band, plus the mean over the two windings. The tiles deliberately enrich for visible ink. They do not sample the whole scroll. [Bridge](https://github.com/ericnyt/vesuvius-3d-recto-stos/tree/c322b77e830dde5fef8e264a37d8a7601706ea9f#other-clean-holdouts-bridge--argus-v3-offset-0) reports 0.7447 band AUC and 0.0098 off-sheet fraction for these windings using Argus v3 with zero depth offset. Its later depth ensemble reports 0.7649 and 0.0226. Treat those numbers as context. We keep our global crop grid and overlap rule and cannot verify that the particular Bridge runs match all our query coordinates, tiling and boundary interpolation. The PHerc. 841 PR test has a more completely documented comparator.

## What happens off the sheet?

Moving a query off a reference surface does not give a new label. The following measurements track what happens to the *association with the original ink* at ±45, ±92.5 and ±140 μm. None enter the primary AUC or AP.

- On normals starting at ink, report the fraction of these six probes with score ≥0.5. This follows the Bridge diagnostic.
- Compare mean scores at ink and background origins within each tile. Average the differences with weights proportional to each tile's ink count. Divide the resulting contrast at an offset by that at zero. Also do this for thresholded scores, selecting a single threshold per segment for 80% recall at zero and using the same fractional tie credit at every offset. Both are post-inference diagnostics.
- As a check, consider a score of 0.40 on ink and 0.05 on background. Copying these values to all depths gives the same perfect on-sheet AUC and zero hits above 0.5 as a field with 0.05 everywhere away from the surface. The two retain 100% and 0% of the contrast, respectively. Neither thresholded bleed alone nor on-sheet AUC measures localization.
- Report each direction separately. Genuine ink, including an impression on an adjacent sheet, can produce residual contrast. See the [Remus analysis of echoes](https://github.com/ruiconte/ink-swarm/blob/0adb666f1f6d079c74b36a5440538e144258cd18/remus/README.md).

## Run

After the [CPU setup](ink-cube.md#quick-check-on-pherc-841), run the [profile scorer](ink_profiles.py). The [PHerc. 1447 loader](ink_1447.py) checks all source digests. Use `--offline cache` after populating the cache. Add `--dense` to materialize all voxels before sampling. The six probes may require extra cubes.

```sh
python3 -m recto.winding.ink_profiles profiles --fetch cache --weights cache/argus-v3.pth --case 0 1 2 58 60
```

[Credits and data terms](../../DATA_SOURCES.md#ink-from-raw-ct-crops). Neither experiment requires training, producing a transcription, or downloading other people's predictions.
