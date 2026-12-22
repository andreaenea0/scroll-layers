# Local context improves the queue but the hard filter loses ink

On [ten regions selected by pzheng460](https://github.com/pzheng460/vesuvius-ink-direction/tree/e85741f732bdd88ed30e9e24badf0134b7eeb6e9/review) we recombined three public Villa probability images, with no additional model inference. On **both** released checkpoints, nearby cross-depth support improved pooled average precision (AP) over the strongest response at each pixel. This passes the [ranking test](https://github.com/andreaenea0/scroll-layers/blob/c8a0f14621e9475b7dc490cc93361829a9044b64/recto/winding/ink-surround.md#development-and-test-plan). The separate test of discarding weak responses **failed**. Keep the original data when reviewing a region.

[Run on three TIFFs](ink-surround.md) · [Per-region measurements](ink-surround.json) · [Scoring code](surround_check.mjs)

## Ranking

| Reverse-direction maps | Model passes | Pooled AP | Mean AP on seven positive regions |
|---|---:|---:|---:|
| Seed 42 maximum | 3 | 0.32135 | 0.36661 |
| Seed 42 with context | 3 | 0.34560 | 0.44302 |
| Seed 43 maximum | 3 | 0.36719 | 0.36352 |
| Seed 43 with context | 3 | **0.43377** | 0.40325 |
| Two-seed mean, published | 6 | 0.37300 | — |
| Seed 42 official mirror | 4 | 0.39545 | **0.50294** |

The pooled measure includes 438,602 cells, 72,183 labelled positive, across PHerc. 500P2, 841 and 9B. Both context scores improve five of seven regions with positives. Pooling tests scores across different regions too. Three zero-positive controls contribute to pooled AP and have no within-region AP. The per-region mean favors the official mirrored prediction. It uses a different number of passes. The seed 43 versus mirror comparison also changes checkpoint.

One of the clearest trade-offs is on PHerc. 841, region 2048/2944. The seed 43 context map improves AP from 0.459 to 0.591 there, while seed 42 drops from 0.730 to 0.627. On the sparse 9B region, even the improved rankings remain weak, at 0.056 and 0.038 for seeds 42 and 43 respectively.

## Hard filtering

| Seed | Method | True positives | False positives | FP on three zero controls |
|---|---|---:|---:|---:|
| 42 | Maximum ≥128 | 28,891 | 55,169 | 9,978 |
| 42 | Scalar ≥130 | 28,240 | 53,269 | 9,501 |
| 42 | Published support filter | 25,494 | 49,791 | 7,918 |
| 42 | Context keep | 27,795 | 51,994 | 9,105 |
| 43 | Maximum ≥128 | 32,533 | 52,810 | 12,880 |
| 43 | Scalar ≥130 | 31,860 | 50,637 | 12,072 |
| 43 | Published support filter | 32,493 | 49,745 | 11,187 |
| 43 | Context keep | 31,881 | 49,439 | 11,351 |

The context rule removes 3,175 and 3,371 false positives respectively, more than the scalar control. It retains 96.2064% and 97.9959% of the true positives. Both are below 98%, the second by just two detections. In contrast, the published support filter passes on seed 43. The fixed context filter retains none of the sparse 9B region's 375 positive cells because neither starting maximum passes 128 on those cells. Counts apply to the annotations. A zero control can still contain unlabelled ink.

## Checks and provenance

All 80 per-crop true and false positive control counts (two cutoffs × two seeds × ten crops × two counts) match [the upstream table](https://github.com/pzheng460/vesuvius-ink-direction/blob/e85741f732bdd88ed30e9e24badf0134b7eeb6e9/review/results.json). The seed 42 peak and mirror APs reproduce to within 2 × 10⁻¹⁶. We used the released arrays, without rerunning the neural networks. On a synthetic 384² example every rank and review pixel matched a separate calculation with SciPy.

Credit [Angelotti et al., *Vesuvius Challenge – CT Scans of Herculaneum Papyri*](https://scrollprize.org/data#how-to-cite), the annotators and Villa model contributors and [pzheng460](https://github.com/pzheng460/vesuvius-ink-direction/tree/e85741f732bdd88ed30e9e24badf0134b7eeb6e9) for sampling, labels, predictions, controls and protocol. We combine scores, test filtering and report aggregate and regional comparisons under [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/).
