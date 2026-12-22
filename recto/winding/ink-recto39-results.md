# Recto on 39 cubes with Reader V3

**Ink Cube missed the [predeclared target](ink-recto39.md#decision-before-running).** With the same weights and the same byte-volume test, Recto scored 0.83904 mean interior peak AUROC and Ink Cube 0.83706. Ink Cube won 17 of the 37 mixed cubes. The target required both a higher mean and at least 19 wins.

[Per-cube scores and hashes](ink-recto39-results.json) · [Run the comparison](ink-recto39.md#reproduce) · [Zeel Patel's results](https://github.com/Kapersky1337/recto-3d/blob/d81c5bb4185cc5905f910b48c5b86879d31b919a/RESULTS.md)

## What changes with depth?

Each method sees one 256³ crop and gives a byte value for each voxel. The evaluator samples a known surface at its center, pools over its normal, or displaces the same window. AUROC gets equal weight per mixed cube. The last row uses only cubes with pairs and counts half for ties within a pair.

| Measure | Recto | Ink Cube | Ink Cube wins / ties / losses |
|---|---:|---:|---:|
| Interior peak ±4, primary | **0.83904** | 0.83706 | 17 / 0 / 20 |
| Peak including edges | **0.83220** | 0.82268 | 17 / 0 / 20 |
| Center only | 0.78393 | **0.84357** | 23 / 0 / 14 |
| Interior mean ±4 | 0.83427 | **0.84150** | 18 / 0 / 19 |
| Displaced peak at −13 | 0.53079 | 0.62307 | 27 / 0 / 10 |
| Displaced peak at +13 | 0.50649 | 0.63954 | 26 / 0 / 11 |
| Local order at 12 pixels | **0.85158** | 0.83796 | 16 / 7 / 9 |

The strong center result comes with a cost. Recto's primary score exceeds both displaced scores in **31/37** cubes, Ink Cube's in **27/37**. Ink Cube can still follow the mark pattern far from the reference depth. Real material can occur there too. A high displaced score alone cannot resolve which layer carries ink.

| Interior peak ±4 | Mixed | Recto | Ink Cube | Ink Cube wins |
|---|---:|---:|---:|---:|
| B1 · PHerc. 846B | 10 | 0.85298 | 0.81010 | 3 |
| C0 · PHerc. 306B | 13 | 0.94256 | 0.91128 | 6 |
| H0 · PHerc. 500P2 | 14 | 0.73295 | 0.78739 | 8 |
| Excluding two H0 crops near training surfaces, all groups | 35 | 0.83757 | 0.83336 | 16 |

Patel's two H0 reversals remain in all applicable scores. At `H0_12_06_06`, Recto has 0.43634 at the main slab and 0.66356 at +13, versus 0.63886 and 0.73137 here. At `H0_17_07_06`, Recto has 0.05379 and 0.96838, versus 0.38565 and 0.55472 here. Both systems score higher away from the nominal slab in these examples.

## Two blank cubes

These have no positive marks. A 0.5 threshold on the peak gives the following interior false positive rates. Neither system's scores should be taken as calibrated probabilities.

| B1 crop | Background sites | Mean Recto | Mean Ink Cube | Recto above 0.5 | Ink Cube above 0.5 |
|---|---:|---:|---:|---:|---:|
| 19_14_11 | 34,818 | 0.05818 | 0.27734 | 0.451% | 0% |
| 19_14_12 | 39,615 | 0.04025 | 0.31988 | 0.472% | 6.816% |

## Scope

All 39 native CT and label identities matched the pinned test. We streamed the crops in round-robin order and reconstructed the labels by source with the original benchmark functions. The frozen detector produced each complete 256³ byte field before scoring with the original `measure`. There were 1,816,513 marks including 540,333 positives. The interior kept 934,336 including 306,646 positives. Local ordering used 27,918 pairs across 32 cubes. Pixels and pairs share strokes.

Ink Cube used the default axis-free stack, CPU bfloat16 reader, two reader threads and no M7. Its 5,890 reader calls took 4,094 s out of 4,806 s of prediction wall time on a shared machine, excluding data preparation and scoring. This is a feasibility measurement. Recto scores come from the original CSV on different hardware. [Attribution and data terms](ink-recto39.md#reproduce).

## Follow-up with automatic direction

The [direction rule](ink-face.md) raised the average interior peak from 0.83706 to **0.84343**. It improved on the original Ink Cube in 23 of the 37 mixed cubes. It won only **18/37 against Recto**, missing the second of the [two conditions specified before this follow-up](https://github.com/andreaenea0/scroll-layers/blob/f1dd916a3d0f31e0b4c2b378a1752ec16d3846f4/recto/winding/ink-recto39-results.md#follow-up). Recto remained ahead on average in two of the three papyri. This is development on a known test set.

| Measure | Recto | Ink Cube with direction | Wins / ties / losses vs Recto |
|---|---:|---:|---:|
| Interior peak ±4 | 0.83904 | 0.84343 | 18 / 0 / 19 |
| Peak including edges | 0.83220 | 0.83399 | 16 / 0 / 21 |
| Center only | 0.78393 | 0.85776 | 24 / 0 / 13 |
| Interior mean ±4 | 0.83427 | 0.84850 | 18 / 0 / 19 |
| Displaced peak at −13 | 0.53079 | 0.60668 | 24 / 0 / 13 |
| Displaced peak at +13 | 0.50649 | 0.61640 | 25 / 0 / 12 |
| Local order at 12 pixels | 0.85158 | 0.86010 | 15 / 6 / 11 |

| Interior peak ±4 | Mixed | Recto | Ink Cube with direction | Wins vs Recto |
|---|---:|---:|---:|---:|
| B1 · PHerc. 846B | 10 | 0.85298 | 0.79436 | 4 |
| C0 · PHerc. 306B | 13 | 0.94256 | 0.92940 | 5 |
| H0 · PHerc. 500P2 | 14 | 0.73295 | 0.79864 | 9 |
| Excluding two H0 crops near training surfaces, all groups | 35 | 0.83757 | 0.84067 | 17 |

The nominal slab beat both offsets in 27/37 cases, unchanged in count. The direction rule gave 0.69730 at the nominal slab and 0.56305 at +13 in `H0_12_06_06`. In `H0_17_07_06` it gave 0.31285 and 0.33184. Low contrast and wrong-layer assignments remain risks.

**Blank-crop warning.** On B1 19_14_11 and 19_14_12 the new background means were 0.33822 and 0.29749. At the 0.5 cutoff, false positives reached **13.774% and 6.871%**, compared with 0.451% and 0.472% for Recto. Please do not threshold these scores at 0.5 to declare ink.

[Per-cube scores and hashes](ink-recto39-face.json). All 39 CT digests and reader hashes match the first run. On the shared CPU machine, 5,890 reader calls took 4,197 s out of 4,944 s for prediction. To rerun, use `--face` on both [predict and collect](ink-recto39.md#reproduce) with a fresh output directory.
