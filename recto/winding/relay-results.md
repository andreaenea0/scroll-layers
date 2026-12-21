# Four marks reach farther on Scroll 1

With the **same four marks, fixed rays, raw CT and Spatial v5 network**, moving the prediction window reduced hits on other labelled sheets by **60.6%** beyond the original 24-voxel reach. It gained **17,506 hits on the requested sheet** there. Both counts improved in **all 13 regions**. The principal cost is four additional local predictions. Some of the decrease in wrong-sheet hits became unlabelled predictions.

[Fixed test and implementation before scoring](https://github.com/andreaenea0/scroll-layers/blob/dea604aa486fdce2f4bbe5ee2a4585bde33a6b14/recto/winding/relay.md) · [Run Relay](relay.md#run) · [Full counts by region and method](relay.csv)

## Beyond the original reach

The [Scroll Trace study](https://github.com/RadmehrVafadar/scroll-trace/blob/38d6f8e437cdcd8978516e0b15588d3759ad276e/docs/surface-spatial.md) specifies 831 guides in 13 regions. We extended this test to 64 voxels on either side. **Wide v5** is our run with a single wide window. **Relay** starts with a 24-voxel half-width and uses the predictions at 20 and 40 as new local guides in each direction. All eligibility and label checks use exactly the same rays. The original guide is excluded.

| Measure over 931,400 eligible rays at distances 26–64 | Wide v5 | Relay |
|---|---:|---:|
| Target ID | 831,835 (89.31%) | **849,341 (91.19%)** |
| Different nonzero ID | 36,466 (3.92%) | **14,385 (1.54%)** |
| Unlabelled | 63,099 | 67,641 |
| Outside | 0 | 33 |
| Traces hitting a different ID at least once | 362 | 185 |

A hit on another ID is a sampled position on a labelled neighbor. Several consecutive hits can belong to one excursion. A trace with no such hits may still leave the target. Unknowns and outside predictions stay in the denominator.

### Changes by region

Each cell gives Relay minus wide v5 in the outer band. Positive in the target column and negative in both error columns favor Relay. Regions use the [upstream order](https://github.com/RadmehrVafadar/scroll-trace/blob/38d6f8e437cdcd8978516e0b15588d3759ad276e/docs/surface-spatial-fresh.json).

| Region | Guides | Eligible | Target | Other ID | Traces hitting other ID |
|---:|---:|---:|---:|---:|---:|
| 0 | 58 | 63,602 | +1051 | -1467 | -16 |
| 1 | 90 | 94,515 | +2948 | -4458 | -19 |
| 2 | 23 | 25,572 | +315 | -259 | -2 |
| 3 | 67 | 73,615 | +2924 | -2112 | -23 |
| 4 | 77 | 87,111 | +3026 | -2878 | -19 |
| 5 | 67 | 74,101 | +585 | -636 | -12 |
| 6 | 61 | 69,222 | +1167 | -1936 | -13 |
| 7 | 64 | 74,309 | +1319 | -2028 | -14 |
| 8 | 71 | 80,088 | +639 | -2341 | -19 |
| 9 | 66 | 76,282 | +988 | -889 | -8 |
| 10 | 77 | 87,482 | +1482 | -1468 | -11 |
| 11 | 55 | 61,270 | +854 | -1133 | -12 |
| 12 | 55 | 64,231 | +208 | -476 | -9 |

### Including the near rows

At the full 64-voxel reach, both methods returned every edge. Across 3,062,754 adjacent grid edges, 69,843 wide-v5 offsets and 37,200 Relay offsets changed by more than eight voxels from their neighbor. This test measures abrupt steps even on unlabelled rays. A smoother prediction may still track the wrong layer.

| Method | Eligible | Target | Other ID | Unlabelled | Outside | Traces hitting other ID |
|---|---:|---:|---:|---:|---:|---:|
| Wide v5 | 1,503,022 | 1,365,199 | 49,550 | 88,273 | 0 | 398 |
| Relay | 1,503,022 | **1,391,275** | **17,056** | 94,658 | 33 | 199 |

## At the original reach

A separate **two-pass** estimate at half-width 24 improved both pooled counts. The target gain is small (+0.10 percentage point), and only **6 of 13** regions gained target hits. Eight had fewer hits on other sheets, two tied and three got worse. Treat the second pass as optional. It was disabled in the long comparison.

| Method | Eligible | Target | Other ID | Unlabelled | Outside | Traces hitting other ID | Steps over 8 of 1,163,114 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Spatial v5 | 569,337 | 541,283 | 1,830 | 26,224 | 0 | 71 | 10,722 |
| Two-pass | 569,337 | 541,863 | 1,400 | 26,074 | 0 | 64 | 10,035 |

Our v5 run matched the published guide, eligibility, target, other, unlabelled, outside and touched-trace counts in every region. All grid edges were present. Other upstream methods can be competitive at this reach. The published Context run has 1,407 hits on other IDs and 532,660 target hits.

## Scope and reproduction

All regions belong to one Z band of Scroll 1. The guide construction and evaluation both use instance labels. The predictors receive only the four marks and CT. The experiment measures agreement with those labels under this sampling rule. It does not measure continuous tracing over a whole turn, new ink, manual tracing time or transfer to a different papyrus. Rays on nearby parts of the same sheet are correlated.

[Install the pinned upstream code and run the test](relay.md#evaluation-fixed-before-running-on-the-13-regions). We used the same CPU libraries and inference path for both methods. We ran alternate region indices in two processes with cached inputs. The CSV's `touch` counts traces, `jump8` counts edges, and `unknown` counts predictions on ID zero. Empty edge fields apply to the outer subset where edge metrics were defined only over the full trace. No new weights were fitted.

Data used in the preparation of this comparison were obtained from the **EduceLab-Scrolls** dataset. Parsons, S., Parker, C. S., Chapman, C., Hayashida, M., & Seales, W. B. (2023). *EduceLab-Scrolls: Verifiable Recovery of Text from Herculaneum Papyri using X-ray CT.* ArXiv [Cs.CV]. [doi:10.48550/arXiv.2304.02084](https://doi.org/10.48550/arXiv.2304.02084). Credit the Vesuvius Challenge for the Scroll 1 volumetric instance labels and the Scroll Trace author for the fixed regions and scoring protocol. Follow the [data terms](https://dl.ash2txt.org/LICENSE.txt) before fetching. All CT, masks and individual scan-derived paths stay local.
