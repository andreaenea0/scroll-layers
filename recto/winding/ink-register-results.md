# Profile alignment loses on transfer

Keep the original [Ink Trace](ink-trace.md) for a new scan. The [profile registration](ink-register.md) made the trace **worse overall** on PHerc. 500P2 and 841 after helping on PHerc. 9B. Both primary criteria in the [fixed transfer plan](https://github.com/andreaenea0/scroll-layers/blob/56a868e74c656e5b35a7e4868cf2c438244f3bd5/recto/winding/ink-register.md) failed. The procedure preserved every vertex mask and did not add edges over four voxels. Those two checks alone would have missed the error.

## One exact XYZ mark per crop

We score all known positions from 24 to 112 voxels from the mark, intersecting the grid along the same inferred depth direction. Every missing intersection counts as a miss. Full protocols and [per-crop counts and timings](ink-register.json) include the plane, fine field and original coarser field used to generate the trace. The two transfer panels were previously used for ink tests. They are separate from the panel used to tune this step.

| Panel | Method | Within 2 | Within 4 | Within 8 | Positions |
|---|---|---:|---:|---:|---:|
| 500P2 | Plane | 32,369 | 63,359 | 122,466 | 254,140 |
| 500P2 | Fine field | 73,446 | 139,964 | 210,246 | 254,140 |
| 500P2 | Original | 101,235 | 165,714 | 223,328 | 254,140 |
| 500P2 | Aligned | 101,148 | 173,059 | 237,485 | 254,140 |
| 841 | Plane | 24,068 | 42,917 | 66,408 | 138,598 |
| 841 | Fine field | 73,688 | 113,535 | 136,291 | 138,598 |
| 841 | Original | 85,425 | 127,914 | 137,217 | 138,598 |
| 841 | Aligned | 49,090 | 77,623 | 115,080 | 138,598 |
| Both | Plane | 56,437 | 106,276 | 188,874 | 392,738 |
| Both | Fine field | 147,134 | 253,499 | 346,537 | 392,738 |
| Both | Original | 186,660 | 293,628 | 360,545 | 392,738 |
| Both | Aligned | 150,238 | 250,682 | 352,565 | 392,738 |
| 9B, development | Plane | 12,093 | 24,459 | 39,464 | 50,185 |
| 9B, development | Fine field | 18,154 | 30,317 | 41,611 | 50,185 |
| 9B, development | Original | 17,023 | 30,761 | 43,748 | 50,185 |
| 9B, development | Aligned | 25,072 | 39,751 | 48,521 | 50,185 |

The two-voxel hit rate on the 31 transfer crops fell from **47.53% to 38.25%**. The four-voxel rate fell from **74.76% to 63.83%**. The two-voxel count improved in 8 of 19 crops on 500P2 and 2 of 12 on 841. On 500P2 the larger tolerances improved. On 841 every tolerance lost.

## Positive labels only

| Panel | Method | Within 2 | Within 4 | Within 8 | Positive cells |
|---|---|---:|---:|---:|---:|
| 500P2 | Original | 27,266 | 46,469 | 64,918 | 71,740 |
| 500P2 | Aligned | 30,484 | 51,214 | 67,248 | 71,740 |
| 841 | Original | 17,013 | 27,115 | 28,792 | 28,792 |
| 841 | Aligned | 7,729 | 12,516 | 18,578 | 28,792 |
| Both | Original | 44,279 | 73,584 | 93,710 | 100,532 |
| Both | Aligned | 38,213 | 63,730 | 85,826 | 100,532 |
| 9B, development | Original | 4,998 | 9,437 | 12,165 | 14,726 |
| 9B, development | Aligned | 8,456 | 12,486 | 14,628 | 14,726 |

These counts measure the distance to positive labels. They do not measure ink detection. An exact mark came from the reference in each crop. Some reference labels are pseudo-labels. A nearby grid can pass the distance test and still follow the wrong face.

## Shape and cost

Both traces intersected every transfer query. They had the same 451,048 complete quads and each had 99 edges over four voxels. The largest edge was 4.94 voxels for both. Constructing the original grids took 60.66 seconds across both panels and alignment added 7.65 seconds, excluding I/O and scoring. Timings depend on CPU load. Agreement of nearby intensity profiles can coexist with large departures from the reference.

[Reproduce](ink-register.md#reproduce) · [Data sources and credits](ink-register.md#credits). The input panels are by [HTC682](https://github.com/HTC682/ink-in-3d/tree/e6c80d47f83d19d056ad8aad7da31a146c3afa03), from [Vesuvius Challenge scans](https://scrollprize.org/data#how-to-cite), surface grids and annotations. Derived measures are [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). New code is MIT.
