# Which positions does one point recover?

A browser-compatible tracer on a 128³ CT chunk produced fewer large misses than the controls. Among **928 marked ink points on six transfer crops, none lay more than eight voxels from the fitted surface**. The strongest control on that measure had 46. Precision at two voxels is a different matter. There, the tangent plane covered 444 ink positions against 431 for Point Patch.

[Method and replay](point-128.md) · [Test fixed before transfer scoring](https://github.com/andreaenea0/scroll-layers/blob/be6829f2b07680a9e7928aa559ff95c5a25844b4/recto/winding/point-128.md) · [Detailed results](point-128.json)

## Six transfer crops

The primary result is a narrow pass. Giving each scroll equal weight, **43.83%** of supported positions were within two voxels, against **43.52%** for the tangent plane. The difference is about 0.30 percentage points. The plane did better on PHerc. 139 and 814. Point Patch's gain on 500P2 outweighed those losses. With two examples per scroll this test offers little evidence of a general advantage at that threshold.

| Method | Within 2, mean per scroll | Within 1 | Within 2 | Within 4 | Over 8 | Within 2 on short cells |
|---|---:|---:|---:|---:|---:|---:|
| Tangent plane | 43.52% | 463 | 914 | 1,426 | 228 | 914 |
| Independent paths | 37.90% | 429 | 809 | 1,485 | 135 | 728 |
| Joint paths | 38.67% | 407 | 824 | 1,480 | 177 | 824 |
| Point Patch | 43.83% | 498 | 937 | 1,665 | 27 | 937 |

All count columns use 2,125 supported positions. On all eight surfaces including development, Point Patch hit the mark exactly, and its longest grid edge was 5.977 voxels or less. A short cell has all four edges at most six voxels. All four methods see just one non-ink position from the labels. Independent and joint paths are our port of [Zeel Patel's One Point](https://github.com/Kapersky1337/one-point/tree/ba6eef2164b5d771637525a1cb017091282730b9), using a smaller crop.

### Ink and distance from the mark

| Method | Ink within 2, mean per scroll | Ink within 2 | Ink within 4 | Ink over 8 | Outer within 2 | Outer over 8 |
|---|---:|---:|---:|---:|---:|---:|
| Tangent plane | 50.96% | 444 | 624 | 112 | 344 | 214 |
| Independent paths | 41.73% | 387 | 695 | 46 | 361 | 128 |
| Joint paths | 42.49% | 391 | 683 | 55 | 352 | 169 |
| Point Patch | 46.15% | 431 | 771 | 0 | 437 | 25 |

Outer counts cover 1,110 supported positions 40 through 56 voxels from the mark. Ink counts include all 928 positive positions 16 through 56 voxels away. The groups overlap.

### Every crop, counts within two voxels

| Crop | Support | Plane | Indep. | Joint | Patch | Ink | Plane | Indep. | Joint | Patch |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 9B A | 294 | 69 | 159 | 210 | 186 | 47 | 13 | 33 | 39 | 38 |
| 9B B | 293 | 222 | 124 | 144 | 232 | 133 | 73 | 32 | 41 | 91 |
| 139 A | 344 | 248 | 94 | 80 | 111 | 88 | 84 | 36 | 30 | 11 |
| 139 B | 343 | 111 | 73 | 74 | 166 | 128 | 44 | 42 | 41 | 92 |
| 500P2 A | 363 | 87 | 130 | 128 | 192 | 210 | 27 | 70 | 59 | 119 |
| 500P2 B | 399 | 140 | 204 | 202 | 196 | 207 | 109 | 88 | 81 | 87 |
| 814 A | 341 | 158 | 180 | 197 | 44 | 174 | 110 | 101 | 130 | 16 |
| 814 B | 335 | 170 | 128 | 143 | 228 | 121 | 70 | 50 | 50 | 106 |

The two 9B examples were used in development and are excluded from both transfer tables. A and B follow the order of the [sample file list](point-128.md#reproduce). The worst short-range loss is 814 A. Joint paths covered 130 of 174 marked ink positions there. Point Patch covered just 16. Inspect the material across adjacent slices before continuing a trace.

The scores count nearby reference points. They do not measure extra area, readability or which layer the mesh follows through a contact. The layer can be wrong even at a small distance. We ran the published JavaScript computation on V8 with all eight original NPZ inputs, checked their embedded CRCs and included all declared cases. We used an in-memory input adapter. The Node shell wrapper was not available for a separate run.

Credit [Kaymue-commits](https://github.com/Kaymue-commits/vesuvius-open-3d-ink-9um/tree/a6a2fde03cc93919e2978b3aa48a00f935891a20), the Vesuvius Challenge scan and annotation teams, C. Thomas, S. Chicoineau and Zeel Patel. [Data and numerical results are CC BY-NC 4.0](https://github.com/Kaymue-commits/vesuvius-open-3d-ink-9um/blob/a6a2fde03cc93919e2978b3aa48a00f935891a20/DATA_LICENSE.md).
