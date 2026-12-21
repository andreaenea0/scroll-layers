# Which winding carries the ink?

Two surfaces can both show high reader scores when only one surface is labelled as ink. Ordinary point AUC mixes many different locations. An off-surface probe can land on real ink. Here we test a more specific decision. Given two almost superimposed locations with separate annotations and exactly one marked as ink, does the voxel field favor the correct one?

This is a fixed evaluation plan for the [original Ink Cube](https://github.com/andreaenea0/scroll-layers/tree/bc7490420bf862246499c45a780e8ea6e2ee2755/recto/winding). We inspected public masks, geometry, label counts and distances and tested the scorer with constant, correct and inverted synthetic answers before evaluation. The [first six tiles](ink-1447.md) have already been scored. The new comparison excludes those tiles on both sides. Input CT crops can still overlap earlier crops. This is a new selection on the same scan.

## Two labelled endpoints

Use the [public PHerc. 1447 masks and meshes](ink-profiles.md) and their centered pixel mapping. Keep certainty ≥100 and a valid interpolating quad. Ink is ≥128.

1. Sample rows and columns divisible by four on w058 and by two on w060. Find reciprocal nearest neighbors between the two 3D lattices.
2. Keep separations in [10, 32) native voxels and require the absolute dot product of the joining direction with **each** reference normal to be at least 0.94. Reject a pair if either endpoint falls inside a previously evaluated 512 × 512 tile. Each endpoint occurs once.
3. For each of the 11,546 remaining columns, query each endpoint and its ±28 μm band of seven samples. No reference mesh enters the predictor. Both endpoint scores use one common field and calibration. Normals are used only for evaluation.

| w058 label | w060 label | Columns |
|---|---|---:|
| Background | Background | 8,269 |
| Background | Ink | 2,009 |
| Ink | Background | 1,143 |
| Ink | Ink | 125 |

The nearest pair is 15.41 voxels apart. These are **two labelled windings**, possibly with unlabelled material between them. The protocol does not check the identity of every intervening layer. It does not resolve leakage closer than the shortest observed separation.

## Scoring

The primary result is **balanced choice accuracy at the two centers**. On the 3,152 mismatched columns, count how often the ink endpoint scores higher. A tie gets half credit. Compute one rate for ink on each side and average the two rates equally. Always choosing w060 gives 63.74% pooled accuracy and only 50% balanced accuracy. Also report the max-in-band variant, per-distance and per-tile results, and how often the paired blank triggers at 80% recall on the ink endpoints of these same columns. Use fractional ties at the recall cutoff.

As a stricter control, form 560 local pairs of columns where the positive side switches. Match opposite label orders by increasing 3D distance between column midpoints from 12 to 128 voxels inclusive, breaking ties by row-major index, with no reuse. Report how often the method gets **both** choices strictly right. An always-one-side rule scores zero here. Also test whether the w058 minus w060 score difference is larger in the w058-positive column than in the other, giving ties half credit. A constant difference scores 50%.

Neighboring labels share strokes and backgrounds. Only two w058 tiles contain both directions of disagreement. The matched columns are highly dependent and cover a small part of this scroll. The masks may miss real ink. Report the individual tiles and avoid treating the columns as independent statistical trials.

## Reproduce

After [the CPU setup](ink-cube.md#quick-check-on-pherc-841), run the [evaluator](ink_pairs.py) with and without the reader. The first command needs only the public reference files. The second runs the frozen reader on 62 overlapping 256³ CT crops. For a populated cache use `--offline cache`.

```sh
python3 -m recto.winding.ink_pairs --fetch cache
python3 -m recto.winding.ink_pairs --fetch cache --weights cache/argus-v3.pth
```

[Credits and data terms](../../DATA_SOURCES.md#ink-from-raw-ct-crops). To compare another 3D predictor use `queries(pair)` to sample its output in z,y,x order, reshape to (11546, 2, 7), then call `report(pair, scores)`. Pass all 161,644 queries, including zeros.
