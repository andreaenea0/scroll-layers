# Ink ranking after removing a winding

[Fixed test](https://github.com/andreaenea0/scroll-layers/blob/a1f10c4e3b8ac246ed69de43814da113a757fbba/recto/stack/layer-plan.md) · [Code](layer_test.py) · [All region scores](layer.json) · [Geometry comparison](ridge-results.md) · [Reader V4 and data credits](../../DATA_SOURCES.md)

**The planned improvement did not hold.** Refining the surface with the native CT reduced mean average precision (AP) from **79.42% to 78.19%**. It improved nine of 27 regions and lost 18. The two methods use the same public Reader V4 and the same mapping from labeled pixels to the reconstruction. The [geometric improvement against ATLAS](ridge-results.md) did not translate to this ink test.

**The original proposal still carries a useful signal.** When we removed the entire middle winding from the reconstruction inputs, the fitted M7 proposal reached 79.42% mean AP. Sampling at the same chart positions on the lower and upper boundaries gave 47.07% and 50.32%. The proposal beat each of those controls in 25 of the 27 regions. Simply taking local M7 peaks was close at 79.08%. The fitted proposal won 17 comparisons against local peaks and lost ten. These are secondary comparisons.

## What was withheld

The reconstruction used the two neighboring meshes and M7. Both refined versions also used CT to move the surface. We used the known annotation locations to pick evaluation windows. No target mesh or annotation entered the solver. Each output supplied 17 CT layers to the frozen reader. Only after inference did we map supervised target pixels to a common 3D chart and score all seven predictions there.

All 27 accepted regions ran on all methods. The global gate declined w041, so three of 30 regions (16–18) had no proposed surface. We report their effect by assigning those three zero scores in the last column. No regions were replaced. The accepted test includes 2,128,316 supervised pixels, with 924,970 marked as ink. A missing prediction ranks below all supported scores. Support counts include repeated lookups. Each region has equal weight.

| Input surface | Supported pixels | Mean AP (%) | Mean AUROC (%) | AP over all 30 (%) |
|---|---:|---:|---:|---:|
| `midpoint` | 2,091,597 | 71.06 | 72.94 | 63.96 |
| `local` | 2,091,597 | 79.08 | 80.00 | 71.17 |
| `review` | 2,085,845 | 79.42 | 80.24 | 71.48 |
| `ridge` | 2,084,280 | 78.19 | 78.72 | 70.37 |
| `local_ridge` | 2,083,014 | 77.99 | 78.55 | 70.19 |
| `lower` | 2,091,597 | 47.07 | 53.53 | 42.36 |
| `upper` | 2,091,597 | 50.32 | 54.99 | 45.29 |

## By winding

All seven columns after the counts are mean AP in percent. `review` is the fitted M7 proposal. `ridge` applies the fine CT correction to that proposal. Local + CT applies the same correction to a pruned local estimate.

| Winding | Regions | Supervised | Ink | Midpoint | Local | Review | Ridge | Local + CT | Lower | Upper |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| w035 | 6 | 483,016 | 188,080 | 68.98 | 79.04 | 76.78 | 77.29 | 77.75 | 37.25 | 52.24 |
| w039 | 4 | 343,940 | 134,672 | 78.36 | 81.95 | 84.43 | 84.41 | 82.48 | 44.34 | 58.03 |
| w040 | 12 | 888,914 | 433,636 | 71.01 | 76.21 | 76.88 | 74.46 | 74.52 | 54.42 | 50.29 |
| w044 | 5 | 412,446 | 168,582 | 67.87 | 83.70 | 84.68 | 83.23 | 83.01 | 43.39 | 41.92 |

## Every accepted region

The first two score columns give AP in percent and the change is in percentage points. The last column is the 90th percentile distance in native voxels between known target points and their nearest samples in the common midpoint chart.

| ID | Winding | Ink / supervised | Review | Ridge | Change | Registration p90 |
|---:|---|---:|---:|---:|---:|---:|
| 0 | w035 | 41,815 / 102,400 | 94.83 | 92.80 | -2.04 | 5.36 |
| 1 | w035 | 37,503 / 102,358 | 78.46 | 77.56 | -0.90 | 19.19 |
| 2 | w035 | 39,800 / 94,198 | 42.02 | 45.63 | 3.62 | 100.43 |
| 3 | w035 | 32,168 / 86,596 | 94.52 | 90.57 | -3.96 | 6.58 |
| 4 | w035 | 21,707 / 46,236 | 67.67 | 70.43 | 2.76 | 51.93 |
| 5 | w035 | 15,087 / 51,228 | 83.20 | 86.77 | 3.56 | 5.14 |
| 6 | w039 | 42,988 / 102,063 | 73.03 | 76.87 | 3.84 | 24.55 |
| 7 | w039 | 39,110 / 102,271 | 88.95 | 92.79 | 3.84 | 7.79 |
| 8 | w039 | 28,740 / 85,807 | 93.07 | 92.95 | -0.12 | 22.01 |
| 9 | w039 | 23,834 / 53,799 | 82.65 | 75.04 | -7.61 | 14.41 |
| 10 | w040 | 43,763 / 101,016 | 95.28 | 94.89 | -0.39 | 9.74 |
| 11 | w040 | 38,613 / 102,400 | 92.87 | 90.79 | -2.09 | 12.88 |
| 12 | w040 | 42,137 / 94,052 | 85.56 | 82.81 | -2.74 | 11.28 |
| 13 | w040 | 45,973 / 91,294 | 79.58 | 75.68 | -3.91 | 43.25 |
| 14 | w040 | 40,897 / 83,822 | 61.47 | 58.63 | -2.84 | 6.21 |
| 15 | w040 | 37,510 / 83,274 | 67.46 | 68.68 | 1.22 | 84.65 |
| 19 | w044 | 45,940 / 100,708 | 86.67 | 84.69 | -1.98 | 10.54 |
| 20 | w044 | 36,999 / 99,277 | 86.54 | 82.49 | -4.04 | 6.84 |
| 21 | w044 | 36,367 / 89,142 | 60.39 | 60.92 | 0.53 | 124.54 |
| 22 | w044 | 29,686 / 72,049 | 94.01 | 91.88 | -2.13 | 14.27 |
| 23 | w044 | 19,590 / 51,270 | 95.78 | 96.15 | 0.37 | 9.44 |
| 24 | w040 | 41,065 / 81,442 | 83.86 | 81.06 | -2.80 | 4.78 |
| 25 | w040 | 49,189 / 72,494 | 90.30 | 89.67 | -0.63 | 8.01 |
| 26 | w040 | 31,282 / 57,146 | 63.35 | 68.83 | 5.48 | 83.38 |
| 27 | w040 | 27,513 / 51,430 | 74.51 | 71.05 | -3.46 | 11.55 |
| 28 | w040 | 25,297 / 39,377 | 86.78 | 75.14 | -11.64 | 4.38 |
| 29 | w040 | 10,397 / 31,167 | 41.56 | 36.33 | -5.23 | 5.86 |

Region 29 illustrates the risk of switching from surface scores to claims about reading. Local M7 reached 58.43% AP, the fitted proposal 41.56% and the CT correction 36.33%. The nearby lower boundary scored 43.49%. A fixed registration can also misplace the target. We kept these points in the score.

## Interpretation and replay

These public regions informed older, shorter extension tests. The reader might have seen the labels during training. Scores can depend on registration, orientation, prevalence and sampling depth. Pixels and regions overlap. This measures a reader's ability to rank **previously labeled** pixels on PHerc. 139 under a specified reconstruction task. It supplies no evidence for new text or for generalization to unknown scrolls.

Run the [published commands](layer-plan.md#run). The reported run reused cached CT profiles and the selected planes of the public label arrays, and split inference by region. The [numerical file](layer.json) retains AP, AUROC, support and registration summaries. It contains no ink imagery or readings.
