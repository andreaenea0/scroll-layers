# Ink Cube on OneSheet Duet

[Results on all 207,417 pairs](ink-duet-results.md) · [Per-scroll, per-distance and gap scores](ink-duet.csv) · [Paired block intervals](ink-duet-intervals.csv)

**Evaluation plan.** Use every pair in [Pray Apostel's OneSheet Duet v0.4.0](https://github.com/praysimanjuntak/onesheet/releases/tag/v0.4.0) at its two native-voxel endpoints. Compare the [frozen predictors](https://github.com/andreaenea0/scroll-layers/tree/92096430ca306ffb2939c592f0db20f8db6f8389/recto/winding) to the supplied STOS and Lift9 v11a raw-CT scores. Also show the supplied Reader V3 and Argus V3 scores on known surfaces as a separate reference. Use the original **source** as our primary method throughout. Report **rank** and **mix** for all cases as secondary comparisons, regardless of which wins.

[Duet definition](https://github.com/praysimanjuntak/onesheet/tree/7a6afc3e5a8605263a2b0b37460a94c3da871a27#duet-which-surface-carries-ink) · [Prediction runner](ink_duet.py) · [Our separate paired-column test](ink-pairs.md)

## Fixed measurement

- **Primary** endpoint average precision (AP) on each scroll and the equally weighted mean. Also report mixed-pair order and, at 80% recall over *all* positive endpoints per scroll, blank-neighbor error, both-ink recovery and both-blank pair error. Use Duet's own scorer. No abstentions. A threshold tie counts as a hit.
- Round the provided z,y,x coordinates to the nearest native voxel, as in Duet's volume loader. Keep both A/B columns and original row order. Every term in the field comes from a 256³ crop and a local direction from the umbilicus. Use the same 192-voxel origin grid, tent blending and fixed reader as [Ink Cube](ink-cube.md). No surface normals, partner scores, labels or pair flags enter inference. No offset maximization.
- On PHerc. 841 this covers 12,738 pairs on 35 crops. On PHerc. 1447 it covers 194,679 pairs on 96 crops. Endpoints are separately labelled, 12–56 voxels apart. They need not be physically adjacent. Nearby pairs share structures. Model-assisted annotations and registration error limit the reference.
- These are external evaluation files on **previously studied scrolls**. Results can overlap other work here on the same labels. We saw Duet's published numbers, inspected the shapes, computed crop coverage and compared the supplied coordinates with the parquet positions before scoring. No Duet data are used for training or model selection.

## Run

After the [CPU setup](ink-cube.md#quick-check-on-pherc-841), run from this repository root. The command checks the 46,199,790-byte Duet release against SHA-256 `d6c1f768926dcdee536aef64c79282de1444139333444d50dacaab012433114a`. For an existing cache, use `--offline cache`.

```sh
python3 -m recto.winding.ink_duet predictions --fetch cache --weights cache/argus-v3.pth
```

Run the upstream scorer separately, using the release's Python environment. The original CLI also has a `--baseline` option.

```sh
unzip cache/onesheet-duet.zip -d duet-score
out="$PWD/predictions"
cd duet-score/onesheet
for scroll in 0841 1447
do
  for method in source rank mix
  do
    uv run --frozen duet_score.py "$scroll" --scores "$out/$scroll-$method.npy"
  done
  for baseline in stos lift9 reader argus
  do
    uv run --frozen duet_score.py "$scroll" --baseline "$baseline"
  done
done
```

Prediction files are float32 NumPy arrays of shape (pairs, 2). Keep them separate from training data. [Credits and license terms](../../DATA_SOURCES.md#ink-from-raw-ct-crops).
