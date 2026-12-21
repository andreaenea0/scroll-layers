# Wider context finds more labeled ink but loses precision on the next winding

On the second winding of PHerc. 1447, using wider neighborhoods on an M7-guided repair increased ink recall at 5% background from **26.98% to 29.51%**. That adds 4,453 marked pixels at the same 24,448 false positives. Average precision fell from 0.53661 to 0.53153. **The two-part transfer test failed.** Keep this score for regional inspection, with the original map available for examining individual strokes.

[Fixed comparison after development on w058](https://github.com/andreaenea0/scroll-layers/blob/2ba9e76eeb68cdbbdfdb87d8df6020f51932c87d/recto/winding/ink-context.md) · [Per-gap numbers](ink-context.json) · [Run locally](ink-context.md#reproduce) · [Original repair study](https://github.com/salasana7/papyrus-repair/blob/bae01dea0e894d54e7e5ff9cf4f21455c4dad67d/RESULTS.md)

## All four input maps

The first three numerical columns show true positives and recall at a matched 5% background budget. The last three are average precision (AP). Original uses the study's Gaussian smoothing. Region is the wider average. Bounded is the secondary clipped version. These are identical raw inputs within each row. The intact surface was rendered separately by the authors and is a reference.

| Turn | Surface | Original | Region | Bounded | AP original | AP region | AP bounded |
|---|---|---:|---:|---:|---:|---:|---:|
| 058 | M7-guided | 89,430 (44.94%) | 99,731 (50.11%) | 99,467 (49.98%) | 0.70707 | 0.71744 | 0.71955 |
| 058 | VC3D | 83,846 (42.13%) | 86,843 (43.64%) | 86,834 (43.63%) | 0.64988 | 0.66050 | 0.66196 |
| 058 | Harmonic | 77,550 (38.97%) | 82,212 (41.31%) | 82,562 (41.49%) | 0.64490 | 0.65211 | 0.64998 |
| 058 | Intact | 97,416 (48.95%) | 108,155 (54.35%) | 106,626 (53.58%) | 0.72458 | 0.74594 | 0.73620 |
| 060 | M7-guided | 47,474 (26.98%) | 51,927 (29.51%) | 52,473 (29.82%) | 0.53661 | 0.53153 | 0.53301 |
| 060 | VC3D | 5,285 (3.00%) | 4,475 (2.54%) | 4,470 (2.54%) | 0.29747 | 0.28562 | 0.28851 |
| 060 | Harmonic | 6,620 (3.76%) | 12,043 (6.84%) | 15,851 (9.01%) | 0.29611 | 0.29231 | 0.31659 |
| 060 | Intact | 50,503 (28.70%) | 49,744 (28.27%) | 48,670 (27.66%) | 0.54532 | 0.54014 | 0.54250 |

- Development w058 has 199,015 ink and 587,417 background positions. All methods fired on 29,370 background pixels. Transfer w060 has 175,989 ink and 488,966 background positions. All methods fired on 24,448.
- Across the two windings at their separate operating points, the guided comparison went from 136,904 to 151,658 of 375,004 marked ink pixels (36.51% to 40.44%) with 53,818 false positives. This pooled figure includes development and cannot replace the w060 result.
- With a separate threshold **inside each individual gap**, Region on guided repairs won recall in nine, tied one and lost ten of 20 scorable gaps. Average precision improved in 11 and fell in nine. Three gaps had background only and one had no certain pixels. These local comparisons and the whole-winding counts use different thresholds.
- Applying the same rule to the intact mesh on w060 also reduced average precision. The unfavorable move is not confined to incorrect repairs. No geometry, CT data, model parameters or labels were altered.

## Checks and limitations

We ran the JavaScript calculations in V8 on the [released arrays](https://github.com/salasana7/papyrus-repair/tree/bae01dea0e894d54e7e5ff9cf4f21455c4dad67d/examples), checking the repository object IDs, ZIP checksums, types, dimensions and rectangular mask layout. The w060 arrays were fetched after the [method commit](https://github.com/andreaenea0/scroll-layers/commit/2ba9e76eeb68cdbbdfdb87d8df6020f51932c87d). The author's original counts matched exactly in all eight comparisons. The largest AP difference from the original controls was less than 3 × 10⁻⁹. Minor differences are consistent with float32 rounding.

Existing predictions make this a test of how to prioritize inspection. A broad score can bleed across a gap boundary. Thresholds depend on the evaluation labels. These results do not establish an improved letter image, an accurate surface or a deployable false-positive rate on a new scroll.

[Credits and data license](ink-context.md#reproduce) · Thanks to the Vesuvius Challenge scanning teams, Youssef Nader and collaborators, Domenico Russo and salasana7. Derived measures are CC BY-NC 4.0.
