# 4,800 pixels of PHerc. 172 w088 from CT crops

**Neither method reached all four targets.** The new direction rule improved both full-strip correlations against both references in both reconstructions. The 2024 results cleared the thresholds against July but missed them against November. All four 2026 comparisons fell short. These numbers measure agreement with two TimeSformer maps. They do not measure text recognition.

[Original test](https://github.com/andreaenea0/scroll-layers/blob/de800b87ffe1ed396209d57b1e7ed89edd63aa96/recto/winding/ink-line172.md) · [Direction test and pilot](https://github.com/andreaenea0/scroll-layers/blob/149e2575ebf2a71c4e29527671043b052cff0eaf/recto/winding/ink-face.md) · [All results](ink-line172-results.json) · [Reproduce](#reproduce)

## Reader V3 on the full strip

The comparison uses all **3,768,000** valid positions and all seven depth samples at every position. Each row gives Pearson correlations with one map. The original targets from [ViewsEngineer's ink3d report](https://github.com/yuichi916/vesuvius-ink3d/blob/770107e72c785aa202f92a31e0ed4d9a7c7f85fc/RESULTS.md#pherc0172--a-line-of-text-from-ct-crops-alone) were **above 0.783 and 0.772** for the first two numerical columns. We use σ 4 px smoothing. The last column also subtracts a σ 40 px background. “Direction” includes both a half turn in the page and the variance weighting of the two faces.

| CT | Method | Map | Mean ±3 | Max ±2 | Center | Mean, local |
|---|---|---|---:|---:|---:|---:|
| 2024 | original | July | 0.79832 | 0.78841 | 0.79677 | 0.60836 |
| 2024 | original | November | 0.70800 | 0.69663 | 0.70958 | 0.48189 |
| 2024 | direction | July | 0.83456 | 0.83123 | 0.83093 | 0.66643 |
| 2024 | direction | November | 0.76320 | 0.75983 | 0.76085 | 0.55804 |
| 2026 | original | July | 0.72943 | 0.71158 | 0.72295 | 0.52221 |
| 2026 | original | November | 0.61017 | 0.60927 | 0.60324 | 0.41857 |
| 2026 | direction | July | 0.75659 | 0.74370 | 0.74813 | 0.55218 |
| 2026 | direction | November | 0.63162 | 0.63459 | 0.62426 | 0.44347 |

The July and November maps themselves correlate at 0.84892 in the 2024 reconstruction and 0.66734 in 2026. A [comparison with the displayed reference](ink-face.md#full-line-comparison) points to November 2024 as a likely match. The external report has 158 fewer sites. Its exact scoring mask and reference are unspecified. These are comparisons across reports.

## Is the gain confined to one part of the strip?

Here each cell shows mean ±3 correlation as **smoothed / local**. We filtered the entire field first. The left third includes the first 480 columns, which are outside the comparison figure. The right third remains weaker in 2024.

| CT | Method | Map | Left | Middle | Right |
|---|---|---|---:|---:|---:|
| 2024 | original | July | 0.8349 / 0.6121 | 0.8141 / 0.6210 | 0.7492 / 0.5928 |
| 2024 | original | November | 0.7566 / 0.5137 | 0.7310 / 0.4869 | 0.6381 / 0.4423 |
| 2024 | direction | July | 0.8703 / 0.6676 | 0.8407 / 0.6800 | 0.8026 / 0.6539 |
| 2024 | direction | November | 0.8195 / 0.5975 | 0.7589 / 0.5410 | 0.7155 / 0.5332 |
| 2026 | original | July | 0.7310 / 0.4940 | 0.7152 / 0.5113 | 0.7458 / 0.5708 |
| 2026 | original | November | 0.6112 / 0.3908 | 0.5642 / 0.4229 | 0.6678 / 0.4536 |
| 2026 | direction | July | 0.7418 / 0.5042 | 0.7558 / 0.5548 | 0.7792 / 0.6115 |
| 2026 | direction | November | 0.6332 / 0.4120 | 0.5818 / 0.4468 | 0.6911 / 0.4841 |

## Adjacent windings

[The fixed distance classes](ink-line-contact.md) use the closest point on an adjacent traced triangle. The table shows mean ±3 after smoothing. The last column lacks local support on one or both neighbors and has no neighbor within eight voxels. Interior is a subset of the preceding column. All values use the full-strip filtering mask.

| CT | Method | Map | ≤4 | >4 to 8 | >8 supported | Interior | Unknown |
|---|---|---|---:|---:|---:|---:|---:|
| 2024 | original | July | 0.85796 | 0.63928 | 0.79543 | 0.79979 | 0.82654 |
| 2024 | original | November | 0.82217 | 0.48632 | 0.70638 | 0.71217 | 0.70504 |
| 2024 | direction | July | 0.87873 | 0.68618 | 0.83090 | 0.83451 | 0.87472 |
| 2024 | direction | November | 0.87038 | 0.54762 | 0.75836 | 0.76406 | 0.78872 |
| 2026 | original | July | 0.85496 | 0.46276 | 0.72618 | 0.73310 | 0.72998 |
| 2026 | original | November | 0.81847 | 0.40180 | 0.60790 | 0.61558 | 0.50354 |
| 2026 | direction | July | 0.83309 | 0.47911 | 0.75789 | 0.76538 | 0.72574 |
| 2026 | direction | November | 0.80305 | 0.43637 | 0.62845 | 0.63591 | 0.52840 |

Correlation is high at the very closest points and lower at intermediate distances. The 2024 direction gain against November remains after restricting to the 2,892,875 interior sites away from both neighboring traces. A strong signal at a contact could arise from either face. This test cannot assign the stroke to a unique winding.

## Reproduce

Run the [ordinary projection](ink-line172.md#reproduce), [direction projection](ink-face.md#run) and [neighbor check](ink-line-contact.md). Repeat the neighbor check with `--face`. The [JSON](ink-line172-results.json) includes raw, smoothed and local scores, both depth reductions and center, results by third, the alternative mask excluding zeros on either reference (3,762,500 positions), and distance controls. Each version used 282 native cubes per scan, with identical CT digests between versions within a scan. The 2024 and 2026 runs used 4,622 and 4,422 reader calls per version. The mesh determines the required crops and readout positions. The predictor receives CT alone.

## Interlaced follow-up

The weaker right third and the better scores on small centered windows suggest a test of additional CT context near crop edges. After scoring, we also tried changing the powers of the scores and the overlap weights on 2024. Neither alone reached the targets. Keep the original tent weights and direction rule. Add a second lattice shifted by 96 voxels in Z, Y and X to the 192-stride grid. This costs 252 additional 256³ crops for **534 total** on 2024. Sum every weighted voxel sample over both lattices before normalizing. Compare all four thresholds again on the same full 2024 support. This is development on a known strip and cannot change the results above.

```sh
python3 -m recto.winding.line_lattice line --scan 0 --plan
python3 -m recto.winding.line_lattice line --scan 0 --fetch --weights reader-v3.pth
python3 -m recto.winding.line_lattice line --scan 0 --score
```

[Credits and data terms](ink-line172.md#reproduce). Credit Angelotti et al., the Vesuvius Challenge teams, the tracers, TimeSformer contributors, Domenico Russo, ViewsEngineer and EconLearn. Original code MIT, measurements CC BY-NC 4.0.
