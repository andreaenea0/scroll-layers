# Finding ink from CT on 74 PHerc. 9B sites

**Ink Cube with Argus v3 passed the [fixed comparison with the official STOS teacher](https://github.com/andreaenea0/scroll-layers/blob/8359ca599334b67a3345f64f0656200441bcbd72/recto/winding/ink-9b-stos.md#comparison-fixed-before-scoring).** The mean within-site average precision was **0.47757** against 0.27258 and 0.23905. Argus won 55 and 58 of 74 sites respectively. Reader V4 failed the [separate decision to replace Argus](https://github.com/andreaenea0/scroll-layers/blob/5e435f7a94511f65eda9f495cb7016d64528f3f6/recto/winding/ink-9b.md#fixed-follow-up).

[All sites and CT hashes](ink-9b-sites.csv) · [Metrics and paired differences](ink-9b-results.json) · [Run Ink Cube](ink-9b.md#reproduce) · [Run STOS](ink-9b-stos.md#run)

**What was measured.** The 131,525 labelled voxels are **Reader v2 pseudo-labels** from the Uniform training kit of [Pray Apostel’s OneSheet](https://github.com/praysimanjuntak/onesheet/blob/7a6afc3e5a8605263a2b0b37460a94c3da871a27/README.md#9b-fixed-74-cube-trial). All methods are frozen. The predictors use only CT, with no supplied surface or axis. We compare agreement with registered labels. There is no official validation split or independent transcription here. STOS lists 9B among its training scans. Prior exposure for all readers is possible.

This test follows a [loss on HTC682’s 9B panel](ink-panels-results.md). None of these 256³ contexts intersects that panel’s bounding box. The earlier loss stands. This test uses different labels and controls.

## Site-weighted and pooled results

| Method | Mean AP | Mean AUROC | Pooled AP | Pooled AUROC |
|---|---:|---:|---:|---:|
| Ink Cube + Argus v3 | 0.47757 | 0.75817 | 0.46433 | 0.83783 |
| Ink Cube + Reader V4 | 0.44376 | 0.73668 | 0.40338 | 0.80365 |
| STOS 128 | 0.27258 | 0.54378 | 0.19139 | 0.57458 |
| STOS 256 | 0.23905 | 0.49810 | 0.18908 | 0.54056 |

All 74 sites include both classes. Each site has equal weight in the first two columns. The mean ink fraction per site is 17.37%. Pooling gives 19,177 positives among 131,525 positions and lets score differences between sites affect the result.

| First method vs second | Mean AP difference | Median difference | Wins / ties / losses |
|---|---:|---:|---:|
| Ink Cube + Argus v3 vs STOS 128 | 0.20499 | 0.08158 | 55 / 0 / 19 |
| Ink Cube + Argus v3 vs STOS 256 | 0.23852 | 0.13780 | 58 / 0 / 16 |
| Ink Cube + Reader V4 vs Ink Cube + Argus v3 | -0.03381 | -0.01485 | 29 / 1 / 44 |
| Ink Cube + Reader V4 vs STOS 128 | 0.17117 | 0.07944 | 58 / 0 / 16 |
| Ink Cube + Reader V4 vs STOS 256 | 0.20471 | 0.10506 | 59 / 0 / 15 |

Both Ink Cube versions take the same CT crops as STOS. The default 128-wide STOS windows use only part of each crop and never see as much context as Ink Cube. STOS 256 uses the whole crop in one call with the same weights. The two Ink Cube versions use 2,146 two-dimensional reader calls each, STOS 128 uses 592 three-dimensional calls and STOS 256 uses 74. These counts do not measure equal work. Ink Cube took longer in this CPU run.

## Can the reader distinguish two nearby sheets?

For every supplied triple compare the score of a positive position with that of a blank on a different nearby segment, then with the supplied permuted blank. The same 215 blanks occur in both columns. There were no ties.

| Method | Above nearby blank | Above permuted blank |
|---|---:|---:|
| Ink Cube + Argus v3 | 208 / 215 | 209 / 215 |
| Ink Cube + Reader V4 | 215 / 215 | 214 / 215 |
| STOS 128 | 178 / 215 | 161 / 215 |
| STOS 256 | 194 / 215 | 178 / 215 |

**Reader V4 won all 215 close comparisons.** This result is concentrated in seven sites, with 104 comparisons in one alone. The high permuted scores suggest that the test includes easily separable positives. A pair may span more than one sheet. Ranking a pair correctly still allows high scores on both.

## At 80% pooled recall

For each method the highest threshold retaining at least 80% of positives kept exactly **15,342**. Thresholds were chosen on these same scores. No probability calibration or fixed deployment cutoff is implied.

| Method | Cutoff | Hits on 112,348 blanks | Nearby blanks hit / 215 | Both positive hits / 37 | Hits on low-intensity probes A / B |
|---|---:|---:|---:|---:|---:|
| Ink Cube + Argus v3 | 0.249204 | 31,065 (27.65%) | 28 | 22 | 6,386 / 3,195 |
| Ink Cube + Reader V4 | 0.295123 | 34,276 (30.51%) | 3 | 6 | 6,523 / 3,388 |
| STOS 128 | 0.0000954453 | 82,995 (73.87%) | 55 | 20 | 7,031 / 6,241 |
| STOS 256 | 0.000121321 | 86,891 (77.34%) | 117 | 14 | 6,399 / 6,430 |

At this cutoff Argus has the fewest overall blank hits. Reader V4 hits only three nearby blanks but recovers both members of just six positive pairs. The 37 positive pairs come from two sites. The paired low-intensity probes, 9,869 per column, have unknown ink status. All 19,738 native intensities matched the supplied bytes.

## Checking the STOS comparison

[Adapter and checkpoint](ink_9b_stos.py) · [Upstream inference](https://github.com/ScrollPrize/villa/blob/728f25be9a086c530cfaed82836b3da0036dc1db/vesuvius/src/vesuvius/ink_detection/stos/infer.py)

All four runs used matching SHA-256 digests on all 74 raw contexts. Neither STOS run had any masked queries. STOS used float32 and Ink Cube used bfloat16 for the reader. Both sets of STOS scores have a long lower tail. We checked the sparse query calculation against the dense reference after seeing the results.

On zero-based sites **0, 37 and 73** we used the pinned Villa functions for native scaling and validity. We ran `infer_bbox` on the central [64,192)³ box with the 128-voxel teacher, batch size 1, step 64, output stride 1, no autocast, and an in-memory CT reader. For the extended 256-voxel context we used the same teacher on the entire crop followed by Villa’s `dense_window_logits` and sigmoid. Across **5,191 queries per configuration**, including low-intensity probes, the largest absolute probability difference from the sparse path was **1.20 × 10⁻⁷ or less**. This checks implementation agreement on those cases. It does not evaluate other STOS variants, full-volume blending or alternative tiling.

[Sources and licenses](ink-9b.md#reproduce) · [STOS and Villa authors](ink-9b-stos.md) · [Data terms](../../DATA_SOURCES.md). Public CT by Angelotti et al. and the Vesuvius Challenge. Credit to OneSheet, the contributors of its registered targets, ruiconte and Domenico Russo. Software MIT. Measurements CC BY-NC 4.0.
