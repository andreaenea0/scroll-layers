# Point Patch on the two One Point groups

**7,057 of 13,697 cells (51.52%)** passed the second-group test with Point Patch. Zeel Patel’s [One Point](https://github.com/Kapersky1337/one-point/tree/ba6eef2164b5d771637525a1cb017091282730b9) joint method passed **4,942 (36.08%)**, and our [shared-context Ink Trace](one-point-results.md) passed **4,964 (36.24%)**. Point Patch gained 2,115 cells over joint and 2,093 over Ink Trace. It beat joint on 21 of the 27 eligible crops and lost on six. The mean paired difference in rates, giving every crop equal weight, was +17.06 percentage points.

[Do those cells connect back to the mark?](point-paths.md#results) · [Use Point Patch](point-patch.md#use-it) · [Test fixed before scoring the second group](https://github.com/andreaenea0/scroll-layers/blob/340d01106eb1c93598921a3672a25d8aea846d38/recto/winding/point-patch.md#fixed-second-group-test) · [Evaluate](one_point_eval.py) · [All aggregate counts](point-patch-results.json)

### What passes

Each method receives the same annotation-selected starting voxel and 145³ CT crop. A **safe2** cell has nine supported probes within two voxels of labelled material and four edges no longer than six voxels. Probes include the four corners, four edge midpoints and diagonal center. The primary support, **fixed3**, is established by known labels at the three original methods' projections. Unknown Point Patch probes fail. Missing and ambiguous projections in the prior Ink Trace comparison also failed. All methods use the same test rays. These labels give proximity to an annotated surface. A nearby annotated layer can pass, so a hit does not establish identity with the original sheet.

**Development.** The first group gave 5,847 of 11,778 to Point Patch, 4,385 to joint and 4,217 to shared-context Ink Trace. Point Patch beat joint on 20 first-group crops and lost on eight. We used the first group in developing the procedure and already knew how joint and Ink Trace performed on both groups before choosing the second-group test. This is a follow-up on known data. The [browser tool](point-web.md) uses a separate 128³ variant and has its [own measurements](point-128-results.md).

### Complete cells on fixed support

| Group | Support | Cells | Test | Tangent | Independent | Joint | Point Patch |
|---|---|---:|---|---:|---:|---:|---:|
| First | fixed3 | 11,778 | within1 | 1,034 | 1,622 | 2,215 | 3,275 |
| First | fixed3 | 11,778 | within2 | 2,653 | 3,763 | 4,427 | 5,847 |
| First | fixed3 | 11,778 | within3 | 4,142 | 5,596 | 6,303 | 7,142 |
| First | fixed3 | 11,778 | long_edges | 0 | 1,613 | 114 | 0 |
| First | fixed3 | 11,778 | safe2 | 2,653 | 3,527 | 4,385 | 5,847 |
| Second | fixed3 | 13,697 | within1 | 1,245 | 2,053 | 2,360 | 3,835 |
| Second | fixed3 | 13,697 | within2 | 3,166 | 4,621 | 4,961 | 7,057 |
| Second | fixed3 | 13,697 | within3 | 4,737 | 6,557 | 6,881 | 8,798 |
| Second | fixed3 | 13,697 | long_edges | 0 | 1,667 | 36 | 0 |
| Second | fixed3 | 13,697 | safe2 | 3,166 | 4,278 | 4,942 | 7,057 |

**long_edges** counts cells with at least one edge over six. It includes all projected cells on the specified support. Lower is better on this row. Point Patch achieves zero by construction. The slope limit can flatten a genuine sharp bend. Even without the edge limit, Point Patch leads on this fixed set at every reported distance.

### Other denominators

**all** uses every attempted location, including unknowns. **common4** requires known labels at all four methods' projections here. The fourth method is Point Patch. The common set for the [earlier fourth method](one-point-results.md) differs. **known** counts supported probes for points and cells with all nine probes supported for cells.

| Group | Support | Cells | Test | Tangent | Independent | Joint | Point Patch |
|---|---|---:|---|---:|---:|---:|---:|
| First | all | 21,504 | known | 13,256 | 16,393 | 16,866 | 16,968 |
| First | all | 21,504 | within1 | 1,163 | 2,826 | 3,688 | 5,450 |
| First | all | 21,504 | within2 | 3,108 | 6,095 | 7,140 | 9,769 |
| First | all | 21,504 | within3 | 4,853 | 8,783 | 10,003 | 11,895 |
| First | all | 21,504 | long_edges | 0 | 2,981 | 173 | 0 |
| First | all | 21,504 | safe2 | 3,108 | 5,792 | 7,084 | 9,769 |
| First | common4 | 11,319 | known | 11,319 | 11,319 | 11,319 | 11,319 |
| First | common4 | 11,319 | within1 | 971 | 1,495 | 2,055 | 3,275 |
| First | common4 | 11,319 | within2 | 2,496 | 3,476 | 4,140 | 5,847 |
| First | common4 | 11,319 | within3 | 3,926 | 5,225 | 5,933 | 7,142 |
| First | common4 | 11,319 | long_edges | 0 | 1,586 | 106 | 0 |
| First | common4 | 11,319 | safe2 | 2,496 | 3,245 | 4,100 | 5,847 |
| Second | all | 20,736 | known | 14,964 | 16,746 | 16,879 | 17,150 |
| Second | all | 20,736 | within1 | 1,427 | 2,953 | 3,463 | 5,208 |
| Second | all | 20,736 | within2 | 3,642 | 6,272 | 6,876 | 9,522 |
| Second | all | 20,736 | within3 | 5,431 | 8,578 | 9,210 | 11,765 |
| Second | all | 20,736 | long_edges | 0 | 2,950 | 55 | 0 |
| Second | all | 20,736 | safe2 | 3,642 | 5,887 | 6,853 | 9,522 |
| Second | common4 | 13,541 | known | 13,541 | 13,541 | 13,541 | 13,541 |
| Second | common4 | 13,541 | within1 | 1,234 | 2,027 | 2,345 | 3,835 |
| Second | common4 | 13,541 | within2 | 3,126 | 4,562 | 4,906 | 7,057 |
| Second | common4 | 13,541 | within3 | 4,674 | 6,451 | 6,794 | 8,798 |
| Second | common4 | 13,541 | long_edges | 0 | 1,633 | 36 | 0 |
| Second | common4 | 13,541 | safe2 | 3,126 | 4,230 | 4,887 | 7,057 |

### Individual points

Points also include intermediate two-voxel rows of the fit. Complete cells above use the four-voxel mesh. **on_label** measures a positive label at the rounded position.

| Group | Support | Points | Test | Tangent | Independent | Joint | Point Patch |
|---|---|---:|---|---:|---:|---:|---:|
| First | fixed3 | 26,661 | known | 26,661 | 26,661 | 26,661 | 25,695 |
| First | fixed3 | 26,661 | within1 | 5,217 | 7,259 | 8,098 | 10,585 |
| First | fixed3 | 26,661 | within2 | 8,930 | 12,194 | 12,834 | 15,351 |
| First | fixed3 | 26,661 | within3 | 12,293 | 15,943 | 16,727 | 17,892 |
| First | fixed3 | 26,661 | on_label | 3,970 | 5,461 | 6,170 | 8,403 |
| First | all | 46,200 | known | 29,520 | 36,660 | 36,971 | 37,354 |
| First | all | 46,200 | within1 | 5,918 | 11,254 | 12,324 | 16,547 |
| First | all | 46,200 | within2 | 10,268 | 18,303 | 19,265 | 23,978 |
| First | all | 46,200 | within3 | 14,048 | 23,632 | 24,789 | 28,026 |
| First | all | 46,200 | on_label | 4,463 | 8,536 | 9,382 | 12,993 |
| First | common4 | 25,695 | known | 25,695 | 25,695 | 25,695 | 25,695 |
| First | common4 | 25,695 | within1 | 4,936 | 6,765 | 7,629 | 10,585 |
| First | common4 | 25,695 | within2 | 8,488 | 11,473 | 12,160 | 15,351 |
| First | common4 | 25,695 | within3 | 11,742 | 15,117 | 15,904 | 17,892 |
| First | common4 | 25,695 | on_label | 3,756 | 5,110 | 5,810 | 8,403 |
| Second | fixed3 | 30,430 | known | 30,430 | 30,430 | 30,430 | 30,126 |
| Second | fixed3 | 30,430 | within1 | 5,918 | 8,609 | 8,623 | 12,270 |
| Second | fixed3 | 30,430 | within2 | 10,209 | 14,227 | 13,975 | 18,045 |
| Second | fixed3 | 30,430 | within3 | 13,503 | 18,117 | 18,114 | 21,436 |
| Second | fixed3 | 30,430 | on_label | 4,532 | 6,702 | 6,449 | 9,765 |
| Second | all | 44,550 | known | 32,946 | 36,834 | 36,996 | 37,543 |
| Second | all | 44,550 | within1 | 6,495 | 11,416 | 11,739 | 15,958 |
| Second | all | 44,550 | within2 | 11,294 | 18,266 | 18,348 | 23,440 |
| Second | all | 44,550 | within3 | 15,015 | 22,824 | 23,235 | 27,705 |
| Second | all | 44,550 | on_label | 4,990 | 8,834 | 8,787 | 12,609 |
| Second | common4 | 30,126 | known | 30,126 | 30,126 | 30,126 | 30,126 |
| Second | common4 | 30,126 | within1 | 5,853 | 8,523 | 8,600 | 12,270 |
| Second | common4 | 30,126 | within2 | 10,075 | 14,087 | 13,891 | 18,045 |
| Second | common4 | 30,126 | within3 | 13,327 | 17,907 | 17,954 | 21,436 |
| Second | common4 | 30,126 | on_label | 4,482 | 6,624 | 6,444 | 9,765 |

### Reproduction and credits

Follow [the input and licensing instructions](one-point.md#reproduce). Use the same pinned One Point revision, locally authorized TIFF pairs and [bounded invocation](point-patch.md#fixed-second-group-test). The two lists have 32 and 31 inputs. The original filters retain 28 and 27. The reference code and the data digests are checked by the evaluator.

For this run we used the evaluator's bounded prediction and scoring functions on local lossless crops. The 145³ CT input and 153³ label box retain the original coordinate parity for rounding. We matched each original method's fixed-support counts per crop to the previous full-input evaluation. The public command accepts the complete inputs. The JSON reports totals by support, and wins, ties, losses and equal-crop differences against joint. No scan content or derived geometry is redistributed.

Credit Zeel Patel for One Point, EduceLab, University of Kentucky, Parsons et al., EduceLab-Scrolls, the Vesuvius Challenge and the surface annotators. Original Point Patch code is MIT. [Data terms](../../DATA_SOURCES.md) apply separately.
