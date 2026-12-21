# How far can you go around PHerc. 139 without a single missing cell?

[Full chart](extended.md) · [Search and sample code](bands.py) · [Counts, intervals and digests](bands.json) · [Contact comparison](contact.md)

**One complete revolution fits in a continuous band about 0.45 mm tall. Two fit in a band about 0.17 mm tall.** These are small, geometrically uninterrupted subsets of the 306.54 cm² grid. They are useful for checking the course of a sheet. The narrow heights and the many missing cells elsewhere limit what can be read from them.

The full grid spans 8.998 turns across different heights. Counting successive angular steps along a fixed row of complete cells gives a very different result. Of 6,428 nonempty rows, 119 have an uninterrupted run of at least one turn, 20 reach two and none reaches three. The median row's longest run is 0.251 turns. **No gap is compressed away.**

| Selection | z at first and last vertex | Height, cells | Width, cells | Length along a row, mm | Area, cm² |
|---|---:|---:|---:|---:|---:|
| Tallest one-turn rectangle | 5062–5110 | 24 | 4,096 | 71.66–71.93 | 0.33601 |
| Tallest two-turn rectangle | 5012–5030 | 9 | 8,192 | 144.49–144.64 | 0.25303 |
| Longest uninterrupted row, extended down | 5064–5068 | 2 | 12,070 | 212.37–212.55 | 0.08336 |

The last row spans **2.9468 turns**. It overlaps the first window. Do not add the areas. Lengths sum straight XYZ edges including local roughness. Axial height uses the 9.362 µm voxel size and the chart’s two-voxel pitch.

## Compare one full turn in three scans

The four groups run consecutively around the turn. Each group shows the same 90° interval, top to bottom in the native T2, January and April scans. We take one direct CT sample per cell at +1.5 native voxels along the outward normal. The gray range is 36–178 for all three and each row is repeated twice for display. CT intensity and registration vary by acquisition. Dark material, gaps in CT support and values below the display window appear black.

![Four consecutive quarter-turns, each shown on the native, January and April scans](../../evidence/band-139.png)

For every cell center compare the mean of five samples at +0.5 to +2.5 voxels with the mean of five at −5.5 to −3.5. Repeat after moving both windows by −6, −3, +3 and +6. Require all 49 profile samples at half-voxel intervals from −12 to +12 to be finite and positive in all three scans. Use the same [transformations and sampling levels](clearance.md#matched-ct-controls) as the earlier clearance test. The next table shows the percentage with positive contrast in **all three acquisitions** at the same shift.

| Band | Usable / all cells | −6 | −3 | Original | +3 | +6 |
|---|---:|---:|---:|---:|---:|---:|
| One turn | 98,115 / 98,304 | 21.37% | 64.18% | **83.02%** | 49.10% | 19.26% |
| Two turns | 73,668 / 73,728 | 22.03% | 59.51% | **79.54%** | 49.64% | 20.74% |
| Longest | 24,089 / 24,140 | 24.88% | 54.00% | **75.10%** | 48.15% | 17.78% |

On the one-turn band the unshifted score ranges from 66.7% to 97.0% over sixteen equal angular sectors. It ranks first among all five shifts simultaneously in all three scans at just 35.94% of valid sites. The analogous figures are 35.36% and 33.42% for the other two bands. Neighbors are correlated. No scan here supplies a human label of sheet identity.

## Check another tracer

All three rectangles lie inside the independent run of [HerculeX Trace on the same M7 box](contact.md#reproduce). Use the same global offset between winding indices as in [the contact study](contact.md#what-the-three-tracers-agree-on). At 102,424 of the 102,425 vertices of the first band, the largest Trace export intersects the same angular ray within two native voxels of the chart. The remaining ray lacks a Trace intersection. In the other two bands every vertex agrees within that tolerance, 81,930 and 36,213 respectively.

Both methods use the same surface prediction. A common error at a contact could propagate through both paths and can still give positive contrast across acquisitions. These are selected examples discovered on known data. They do not prove physical sheet identity. Our [disputed fork](contact.md) lies in a different range of angular columns.

## Reproduce

Build the [extended chart](extended.md#grow-from-the-seed), then generate the [Trace pilot](contact.md#reproduce). Only the Trace portion of those instructions is needed. The program scans all chart rows to locate the three rectangles. For fixed widths, it tracks the last absent cell in every column and computes a sliding minimum over consecutive column heights. Ties use the first ending row and leftmost column. For the longest row it extends the selected run down while every cell survives. It then samples all cells of each rectangle, without any CT-driven selection.

```sh
python3 -m pip install pillow requests imagecodecs
python3 -m recto.winding.bands extended/chart.npz bands --trace TRACE --fetch cache --tifxyz
```

Open `bands/turn.tifxyz`, `bands/twice.tifxyz` or `bands/long.tifxyz` as a separate review segment in volume `20250728140407`. The output JSON includes the number of valid sites and joint positives in each 256-column sector. The `both` field counts positives across all volumes included through that row, so `apr.both` covers three acquisitions. The [data credits and terms](../../DATA_SOURCES.md) apply.
