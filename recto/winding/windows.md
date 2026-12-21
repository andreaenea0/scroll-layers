# Extract a rectangular patch without holes

[Extractor](windows.py) · [Area search](rectangles.cpp) · [Checks](test_windows.py) · [Second CT acquisition](window_check.py) · [Sources](../../DATA_SOURCES.md)

The local [M7 sweep](sweep-plan.md) can return long but irregular grids. This command finds rectangles with **every grid cell present**, writes a TIFXYZ for VC3D and leaves the source alone. It never fills a missing face to make a bigger rectangle. It works on PHerc. 139 acquisition `20250728140407` with 9.362 µm voxels.

## Start with one block

On Linux, use Python 3.12 and a C++17 compiler. The first call downloads public M7 blocks. No CT, labels or manually drawn meshes enter the extraction.

```sh
python3 -m pip install -r recto/flow/requirements.txt
python3 -m recto.winding.windows small --survey survey --start 14208 --blocks 1 --count 1 --build --fetch cache
```

Open `small/window-00.tifxyz` in VC3D. Step along XY, particularly near contacts with adjacent sheets. A complete grid can still switch sheets. This block produced 48 candidates at or above 0.1 cm². The largest was 96 × 1,512 vertices, 143,545 cells and 0.37139 cm². The M7 block extraction took about 29 seconds on one CPU run with data local. Download, compilation and rectangle search time are additional.

## Extend in height

```sh
python3 -m recto.winding.windows strips --survey survey --start 13824 --blocks 9 --count 3 --fetch cache
```

The previous block is reused. Keep the survey directory specific to the original scan, M7 release and solver settings. Use a fresh output directory each time. For a complete local M7 root, use `--offline cache --m7 /path/to/volume.zarr` in place of `--fetch cache`. A local root must contain level 0. As in the original sweep, missing local chunks are treated as sparse zero fill.

We chose this height range after exploring the scan. Across the nine blocks, the search found **263 candidate rectangles** of at least 0.1 cm². The sum of their triangle areas is 50.76 cm². This total does not exclude overlap. The three top outputs contain **1,185,789 complete cells and 3.202 cm²**. We read all three XYZ planes back, checked the digests and recomputed area directly from their 3D triangles.

| Output | Axial range, inclusive | Vertices | Cells | Area, cm² |
|---|---:|---:|---:|---:|
| 00 | 14270–15282 | 507 × 754 | 381,018 | 1.10743 |
| 01 | 13932–14658 | 364 × 1,258 | 456,291 | 1.08747 |
| 02 | 14294–15350 | 529 × 661 | 348,480 | 1.00685 |

These three examples lie beyond the axial extent of the 38 registered meshes and 1,178 eligible ATLAS-15k patches in our [earlier reference set](extended.md). They have no accuracy score against those meshes. Absence of a reference here tells us nothing about whether other tracers have visited this material.

## Check the signal in another scan

This optional step downloads the corresponding raw CT blocks and the January 2026 registration. It can use several GB of cache. The scorer reports measurements and leaves the geometry unchanged.

```sh
python3 -m pip install requests pillow
python3 -m recto.winding.window_check strips/window-0?.npz --fetch cache
```

At every fifth cell in both grid axes, take the midpoint of the diagonal and the unit outward cross product of the two diagonals. Sample both CT acquisitions along the normal from −12 to +12 in half-voxel steps, using the [published transform](regional_scan.py). Keep positions supported by both. For offset *d*, contrast is mean intensity around *d* + 1.5 minus mean intensity around *d* − 4.5, averaging over ±1 voxel. This measures a face-to-gap difference.

We compare the original trace to offsets of −3 and +3, then choose the offset from −6 to +6 that maximizes **native** contrast minus twice the squared offset. The second acquisition evaluates that choice at the same physical point. These are exploratory checks. Both acquisitions image the same material. A bright local feature can be on the wrong layer.

| Output | Paired positions | January positive at −3 | At original | At +3 | At native-selected offset | Absolute offset ≥4 |
|---|---:|---:|---:|---:|---:|---:|
| 00 | 15,402 | 8,986 | 12,713 | 9,080 | 15,139 | 865 |
| 01 | 18,396 | 10,667 | 15,259 | 11,334 | 18,204 | 1,165 |
| 02 | 13,992 | 6,915 | 9,538 | 8,510 | 13,587 | 1,254 |
| Total | 47,790 | 26,568 | 37,510 | 28,924 | 46,930 | 3,284 |

The share positive in January rises from 78.49% to 98.20%. Requiring more than 15 intensity units changes 69.03% to 94.60%. This diagnostic maximizes local contrast. It cannot certify continuity or a better input for ink detection. We found that [moving a surface toward a CT ridge can hurt a reader](drift.md).

## How the rectangle is selected

1. Trace candidate sheets from the M7 volume, split on complete cells, then [align consecutive slabs](seams.py). For a selected link, require adjacent faces on both sides, a radial change of at most two voxels on both endpoints and a consistent triangle orientation. Mark the individual admissible bridge cells. Remove unintended cells created by the vertex mask. Recheck steep edges, winding order and folds.
2. Scan rows of complete faces, keeping a histogram of consecutive valid rows per column. A monotone stack enumerates maximal rectangles. A summed-area table gives their **3D triangle area**, including surface slope. These operations are linear in the number of grid positions. Keep one rectangle per joined group.
3. Default `wide` maximizes area subject to at least 54 cells along both grid axes. `--mode area` drops that requirement. `--mode square` prioritizes the shorter side measured in grid steps. Grid pitch in the angular direction varies with radius. A nominally square strip need not be physically square. `--min-area` gives the final cutoff in cm².

Run `python3 -m unittest recto.winding.test_windows` to compare the search with exhaustive enumeration on small masked grids. In each output, `report.json` contains the surface digest, counts, area and orientation check. The companion NPZ holds the polar grid for follow-up measurements. There is no text or ink inference in this tool.

## Check every joint

Only two of the fourteen seam rows fall on the five-cell sampling grid above. Use [the seam audit](window_seams.py) to inspect **all 12,093 connecting faces**. The report lists each joint separately and the optional marker file highlights the weakest positions shared by both acquisitions.

```sh
python3 -m recto.winding.window_seams strips/window-0?.npz --fetch cache --review seams.json
```

Open the matching window on volume `20250728140407`. **Load point collections in an isolated copy. VC3D can replace existing annotations.** The new VC3D v1 file groups markers by window and the first z of the next slab. Each marker is halfway between the two grid rows at the center of the face. Use absolute XY slices on both sides. Inspect the material through the gap before accepting a joint.

For each connecting face we take four consecutive horizontal edge midpoints on fixed axial planes. At the same angular column we sample CT radially in XY, independent of the fit normal. The middle two profiles span the join. The preceding pair and the following pair stay inside their respective slabs. Every pair is two voxels apart in z. Compare the central 25 values (−6 to +6 voxels at half-voxel spacing) by Pearson correlation. Sample the identical profiles through the January registration. Require all four 49-value depth profiles to be positive in both scans, with constant central profiles scored as zero correlation.

| Window | Next z | Paired faces | Native across | Native inside | January across | January inside | Both below 0.25 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 00 | 14400 | 753 | 0.844 | 0.842 | 0.752 | 0.759 | 12 |
| 00 | 14592 | 753 | 0.916 | 0.901 | 0.855 | 0.843 | 2 |
| 00 | 14784 | 753 | 0.891 | 0.898 | 0.806 | 0.813 | 14 |
| 00 | 14976 | 753 | 0.899 | 0.909 | 0.823 | 0.828 | 2 |
| 00 | 15168 | 753 | 0.917 | 0.909 | 0.837 | 0.822 | 3 |
| 01 | 14016 | 1,257 | 0.893 | 0.895 | 0.819 | 0.820 | 18 |
| 01 | 14208 | 1,257 | 0.875 | 0.889 | 0.803 | 0.805 | 24 |
| 01 | 14400 | 1,257 | 0.858 | 0.864 | 0.775 | 0.773 | 15 |
| 01 | 14592 | 1,257 | 0.873 | 0.857 | 0.782 | 0.769 | 8 |
| 02 | 14400 | 660 | 0.832 | 0.831 | 0.751 | 0.743 | 6 |
| 02 | 14592 | 660 | 0.885 | 0.874 | 0.806 | 0.801 | 1 |
| 02 | 14784 | 660 | 0.896 | 0.900 | 0.817 | 0.818 | 1 |
| 02 | 14976 | 660 | 0.878 | 0.863 | 0.773 | 0.762 | 3 |
| 02 | 15168 | 660 | 0.922 | 0.928 | 0.855 | 0.859 | 4 |
| All | | 12,093 | 0.883 | 0.882 | 0.803 | 0.800 | 113 |

No faces were excluded by the intensity check. Shifting the second profile by −6 or +6 voxels gives mean correlations of −0.224 and −0.251 in the native scan, −0.159 and −0.180 in January. In 356 native and 439 January pairs **at least one offset scores better** than the actual join. Native correlation falls below 0.25 at 164 positions, January at 291, and both at 113. These last 113 positions are the review markers. The largest count occurs in window 01 near z 14208. A weak score can reflect a damaged region. A strong match can occur on adjacent layers. The comparison tests local profile continuity and cannot establish the identity of the entire sheet.

After inspecting the surface, [flatten the grid at physical scale](rectify.md) and sample 17 measured CT layers.
