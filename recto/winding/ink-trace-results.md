# How much of the sheet can one point recover?

From a correct point in a raw CT crop, [Ink Trace](ink-trace.md) improved both measures in the [fixed comparison](https://github.com/andreaenea0/scroll-layers/blob/2ab660bffa3126e31d28351d886420f83b455a82/recto/winding/ink-trace.md#fixed-transfer-check). Relative to taking the Ink Cube surface through the same mark, it put **2,492 more positions within two voxels** of the reference. It cut the number over eight voxels or missing from **2,602 to 1,610**. A four-voxel seed error was enough to lose much of the precision.

[All counts by crop, seed, method and ink status](ink-trace.csv) · [Evaluation code](ink_trace_test.py) · [Input credits](../../DATA_SOURCES.md)

[Separate One Point test](one-point-results.md). On 55 eligible cubes in Zeel Patel’s two groups, Ink Trace recovered 521 more complete cells within two voxels than joint on identical input. Joint recovered 146 more after requiring short edges.

## Transfer on 55 crops

| Method | Supported | Within 2 | Within 4 | Over 8 | Over 16 |
|---|---:|---:|---:|---:|---:|
| Plane | 45,964 | 10,629 (23.12%) | 19,514 (42.45%) | 13,870 | 3,744 |
| Fine Ink Cube field | 45,962 | 17,978 (39.11%) | 31,082 (67.62%) | 2,600 | 104 |
| Ink Trace | 45,964 | 20,470 (44.53%) | 34,547 (75.16%) | 1,610 | 0 |

All rates use 45,964 comparisons. There are 42,085 distinct reference indices across these four segments. Some crop contexts overlap. The evaluator supplies only a seed location to the tracer. It tests the other points in the annulus from 24 to 112 voxels. Ink status is used to design and evaluate the test. The mesh algorithm takes only the raw cube and the mark.

Ink Trace improved the two-voxel count in 37 crops and lost in 18 relative to the fine field. The over-eight-or-missing count improved in 38, tied in 13 and worsened in four. On the smaller transfer segment of PHerc. 841 this last count increased from 179 to 232. The absence of errors over 16 on the combined transfer set does not generalize to development, where Ink Trace had 105 and the fine field had 71.

| Reference subset | Comparisons | Plane within 2 | Fine within 2 | Trace within 2 | Fine over 8 or missing | Trace over 8 or missing |
|---|---:|---:|---:|---:|---:|---:|
| Ink | 21,139 | 5,295 | 8,657 (40.95%) | 10,031 (47.45%) | 1,144 | 663 |
| Blank | 24,825 | 5,334 | 9,321 (37.55%) | 10,439 (42.05%) | 1,458 | 947 |

## By segment and mark placement

Each entry gives **within two / over eight or missing**. Smaller errors can still put a reader on the wrong side of a sheet. The sign of a seed displacement follows the supplied reference normal.

| Set | Crops | Comparisons | Plane | Fine field | Ink Trace |
|---|---:|---:|---:|---:|---:|
| Transfer, all | 55 | 45,964 | 10,629 / 13,870 | 17,978 / 2,602 | 20,470 / 1,610 |
| 841 …144552896 | 11 | 11,743 | 3,048 / 2,703 | 5,968 / 83 | 6,651 / 0 |
| 841 …174252405 | 3 | 4,114 | 363 / 2,837 | 1,556 / 179 | 1,661 / 232 |
| 1447 w058 | 21 | 15,688 | 3,923 / 4,838 | 6,348 / 726 | 6,917 / 420 |
| 1447 w060 | 20 | 14,419 | 3,295 / 3,492 | 4,106 / 1,614 | 5,241 / 958 |
| Development, 841 w00 | 16 | 16,336 | 2,138 / 8,780 | 5,864 / 1,311 | 7,422 / 873 |
| Transfer, −4 | 55 | 45,964 | 9,143 / 14,909 | 11,054 / 6,970 | 11,603 / 4,612 |
| Transfer, +4 | 55 | 45,964 | 6,933 / 18,684 | 10,300 / 9,268 | 9,442 / 7,703 |

With a +4 seed error the two-voxel rate dropped to 20.54%, below the fine field at 22.41%. If using an automatic ink marker, first inspect the material in XY. These trials test a click on a known sheet. They cannot establish automatic peak accuracy, sheet identity or text recovery. The [w058 reference itself may contain errors](https://github.com/ScrollPrize/villa/issues/3076).

## Independent rendering check

On [the PHerc. 841 example](ink-trace.md), a TIFXYZ from peak 1 was loaded into the official Linux `vc_render_tifxyz` binary ([Villa revision](https://github.com/ScrollPrize/villa/tree/f7756c758c450880389ca0e48acc0d3a95b43099)). We rendered the native-coordinate ink overlay, then compared the result to trilinear samples after bilinear mesh lookup. Of the 56,820 pixels with a full interpolation cell, 56,036 (98.62%) agreed within one byte level. The remaining 784 differed by more. This uses the best of five tested grid offsets, sampling at (pixel + 0.5) / 2 along each grid axis. This checks that the renderer can use the surface. It gives no evidence about the presence of ink.
