# One Point on both labelled CT groups

[Ink Trace](ink-trace.md) put all nine probes within two voxels of an annotated surface on **9,909 of 25,475 complete cells**. Zeel Patel’s [One Point](https://github.com/Kapersky1337/one-point/tree/ba6eef2164b5d771637525a1cb017091282730b9) joint method did so on **9,388**. The increase in the primary comparison is 521 cells, from 36.85% to 38.90%. The advantage reverses if a cell must also have every edge at most six voxels long. Joint then leads **9,327 to 9,181**. In a [later comparison with an explicit edge bound](point-patch-results.md), Point Patch beat both methods under this stricter criterion.

[Plan fixed before running the cubes](https://github.com/andreaenea0/scroll-layers/blob/157c0eaf339bb858850fd1178f6f318fc656b3bb/recto/winding/one-point.md) · [Run locally](one-point.md#reproduce) · [Source](one_point_eval.py) · [All aggregate counts](one-point-results.json)

We checked the pinned filenames and SHA-256 digests of all 63 image and label pairs. We reproduced the original methods and their counts on both groups. The same 28 and 27 crops qualified. Each method saw the same marked voxel and the same 145³ CT box. Ink Trace repeats boundary values to fit its 256³ input. The original methods use the reference code. No ink model or surface mesh is supplied.

[Follow-up with an explicit edge bound](point-patch.md) · [Fixed second-group test](point-patch.md#fixed-second-group-test)

## Complete cells

A cell has four corners, four edge midpoints and the center of the prescribed diagonal. All nine probes must have known labels and lie within the given distance of a positive voxel. The primary set is fixed by the three existing methods. Missing, ambiguous and unknown Ink Trace projections all fail. Each long-edge count includes any fully projected cell with at least one edge over six. The safe2 row adds the edge limit to the two-voxel test.

| Group | Cells | Criterion | Tangent | Independent | Joint | Ink Trace |
|---|---:|---|---:|---:|---:|---:|
| First | 11,778 | within1 | 1,034 | 1,622 | 2,215 | 2,125 |
| First | 11,778 | within2 | 2,653 | 3,763 | 4,427 | 4,492 |
| First | 11,778 | within3 | 4,142 | 5,596 | 6,303 | 6,242 |
| First | 11,778 | long_edges | 0 | 1,613 | 114 | 954 |
| First | 11,778 | safe2 | 2,653 | 3,527 | 4,385 | 4,217 |
| Second | 13,697 | within1 | 1,245 | 2,053 | 2,360 | 2,563 |
| Second | 13,697 | within2 | 3,166 | 4,621 | 4,961 | 5,417 |
| Second | 13,697 | within3 | 4,737 | 6,557 | 6,881 | 7,390 |
| Second | 13,697 | long_edges | 0 | 1,667 | 36 | 1,307 |
| Second | 13,697 | safe2 | 3,166 | 4,278 | 4,942 | 4,964 |
| Pooled | 25,475 | within1 | 2,279 | 3,675 | 4,575 | 4,688 |
| Pooled | 25,475 | within2 | 5,819 | 8,384 | 9,388 | 9,909 |
| Pooled | 25,475 | within3 | 8,879 | 12,153 | 13,184 | 13,632 |
| Pooled | 25,475 | long_edges | 0 | 3,280 | 150 | 2,261 |
| Pooled | 25,475 | safe2 | 5,819 | 7,805 | 9,327 | 9,181 |

Ink Trace gave more primary hits on 29 of 55 crops and fewer on 26. The equal-crop difference was +1.97 percentage points. With the edge limit these counts changed to 24 and 31. Long edges are measured in the benchmark's projected grid. Either a real steep slope or a jump can produce one. The primary test alone cannot distinguish them.

## Coverage and points

The all-attempted rows charge failures to **every** method. The common-support rows select cells or points with known labels under all four predictions and can favor methods with less coverage. Ink Trace produced 23,077 complete projections on the primary set, of which 20,929 had known labels at all probes. Single-probe hits on the fixed set favor joint, despite the gain for complete cells.

| Set | Trials | Criterion | Tangent | Independent | Joint | Ink Trace |
|---|---:|---|---:|---:|---:|---:|
| All cells | 42,240 | within2 | 6,750 | 12,367 | 14,016 | 14,828 |
| All cells | 42,240 | long_edges | 0 | 5,931 | 228 | 3,858 |
| All cells | 42,240 | safe2 | 6,750 | 11,679 | 13,937 | 13,642 |
| Common cells | 20,929 | within2 | 5,019 | 7,169 | 8,020 | 9,909 |
| Common cells | 20,929 | long_edges | 0 | 2,356 | 98 | 2,091 |
| Common cells | 20,929 | safe2 | 5,019 | 6,725 | 7,993 | 9,181 |
| All points | 90,750 | within2 | 21,562 | 36,569 | 37,613 | 37,761 |
| Fixed points | 57,091 | within1 | 11,135 | 15,868 | 16,721 | 15,426 |
| Fixed points | 57,091 | within2 | 19,139 | 26,421 | 26,809 | 26,167 |
| Fixed points | 57,091 | within3 | 25,796 | 34,060 | 34,841 | 33,968 |
| Common points | 47,679 | within2 | 16,229 | 22,454 | 22,821 | 26,167 |

## More context

With Ink Trace's native 256³ CT context, the primary count increases to 10,153 (4,626 + 5,527) and the count with the edge limit drops to 9,146. This gives Ink Trace additional input. The JSON reports both contexts separately.

These are voxelized surface annotations. Nearby positives can come from another sheet and neighboring probes share cells. No text was recovered by this test. Credit Zeel Patel for the test design, two manifests, reference methods and scorer, EduceLab, University of Kentucky, Parsons et al., [EduceLab-Scrolls](https://doi.org/10.48550/arXiv.2304.02084), the Vesuvius Challenge and the surface annotators for the inputs. [Data terms and provenance](one-point.md#reproduce). The comparison ran locally. No scan content or per-cube coordinates are distributed.
