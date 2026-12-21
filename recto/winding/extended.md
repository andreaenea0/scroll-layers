# A larger connected grid and a smaller patch to inspect

PHerc. 139 · acquisition `20250728140407` · 9.362 µm · [measurements and digests](extended.json) · [uninterrupted turns in three scans](bands.md) · [where the trace may switch sheets](contact.md)

To trace multiple components from a single block, see the [cylindrical sweep and its matched comparison with Trace](sweep-plan.md).

The [M7-only tracer](unroll.md) now runs to loss of support at both ends of this seed. The resulting **306.54 cm²** grid overlaps much of the public record. To find useful review targets we removed more and more known geometry, including the outputs of other tracers. **94.51 cm²** survives the four-voxel clearance test against 2,975 grids. A single connected **9.99 cm²** patch can be extracted and opened as a separate TIFXYZ. The scans below show what a reviewer gets there.

An offset face of an already known sheet can pass this test. So can an incorrect trace. Some rival outputs have a much smaller field of view. There is no claim of previously unseen papyrus, a complete physical winding or readable text.

## Inspect the separated patch

| Native CT on the grid | Native CT at +1.5 voxels | January scan at the same offset | Native XY and proposed trace |
|---|---|---|---|
| ![Surface, z near 9224](../../evidence/separated-0-surface.png) | ![Inset, z near 9224](../../evidence/separated-0-inset.png) | ![January, z near 9224](../../evidence/separated-0-january.png) | ![Section, z near 9224](../../evidence/separated-0-xy.png) |
| ![Surface, z near 10746](../../evidence/separated-1-surface.png) | ![Inset, z near 10746](../../evidence/separated-1-inset.png) | ![January, z near 10746](../../evidence/separated-1-january.png) | ![Section, z near 10746](../../evidence/separated-1-xy.png) |
| ![Surface, z near 12076](../../evidence/separated-2-surface.png) | ![Inset, z near 12076](../../evidence/separated-2-inset.png) | ![January, z near 12076](../../evidence/separated-2-january.png) | ![Section, z near 12076](../../evidence/separated-2-xy.png) |

Each row uses the densest 176 × 224 cell window in one axial third between z = 7800 and 13952. We search every eight cells, then sample each complete cell four times. Black gaps indicate missing support or zero displayed intensity. The gray range is fixed at 36–178. The CT section passes through the nearest sampled point to the center of the window. Centers are near z = 9224, 10746 and 12076. Views are selected for coverage. They do not measure error.

The surface is traced from M7 in the native volume. For January we transform each displayed offset position into the separate 2.399 µm acquisition and sample it at 4.798 µm. No generative filling, ink inference or registration to these pictures is involved. [Plot code](isolate_views.py) · [scan attribution and terms](../../DATA_SOURCES.md)

## Grow from the seed

Use a fresh destination, Python 3.10+, Linux and a C++17 compiler. The [small pilot](unroll.md#run-it) is an easier first run. The extended grid alone takes about 2.89 GB as three float32 arrays, before viewer or working memory. Omit `--tifxyz` to skip this export. The clearance and patch commands only need the resulting `chart.npz`.

```sh
python3 -m pip install -r recto/flow/requirements.txt
python3 -m recto.winding.unroll extended --build --fetch cache --slabs 64 --tifxyz
```

The growth limit is 64 extra slabs per side. Growth stopped early in both directions. The saved mask spans samples at z = 1436 through 14292, inside a 6528 × 36856 array with z origin 1344. The retained grid contains 86,141,985 vertices and 84,637,964 complete cells. Its angular extent is 8.997803 turns around (3100, 3450). This is the extent of a connected set across many heights. A horizontal path need not traverse all those turns. After six rounds of erosion the largest component still spans 8.994873 turns. A [small cut at a contact](contact.md#remove-the-uncertain-part) changes that last figure substantially.

We replayed the growth in stages with cached slabs. The measurements use the released growth and export routines. An earlier experimental run differed at 24 vertex support decisions between z = 7988 and 8036. Common radii agreed. We recomputed distances for the changed positions and regenerated the cell bounds and areas. The extracted XYZ, all 153,948 sample coordinates and their normals were identical, so we retained their measured CT profiles. The [Reader test](chart-reader.md) used the earlier run and its sampled inputs also agree.

## Increase the comparison set

The next row always adds to the rows above. Each test uses complete triangles in the native frame. The [clearance method](clearance.md#clearance-over-entire-triangles) uses a conservative lower bound over a whole cell. A cell only counts if the bound strictly exceeds the threshold. This measures geometric separation from the listed inputs. The 2,975 grids include overlapping surfaces and automatically generated proposals.

| Add to inventory | Grids added | Area >4 voxels, cm² | Largest by cell count, cm² | Area >8 voxels, cm² |
|---|---:|---:|---:|---:|
| Registered w023–w059 and title | 38 | 120.90 | 26.00 | 108.22 |
| ATLAS-15k | 1,178 | 113.51 | 24.67 | 100.42 |
| Atlas Phase Unwrap v2.0.0 | 1,428 | 110.09 | 23.14 | 98.01 |
| Interleaf w046–047 and w049–051 | 2 | 95.33 | 9.99 | 86.26 |
| HerculeX Trace, local pilot | 329 | **94.51** | **9.99** | **85.75** |

At four voxels there are 12,491 components. The largest by cell count starts with 2,455,344 cells. Keeping the vertices alone would induce 84 extra cells at the boundary. Trimming and keeping the largest connected remainder costs 141 original cells. The export has **2,455,203 cells**, 2,527,176 vertices and an area of **9.99312 cm²**. Each exported cell passes the original bound. The export spans 0.75708 turns. At eight voxels the largest untrimmed component measures 9.86 cm².

## Does the expected CT transition persist?

On every fourth row and column of the selected component before trimming, compare the mean signal over +0.5 to +2.5 voxels with the mean over −5.5 to −3.5 along the normal. Move both windows together for each control. Require all 49 half-voxel samples from −12 to +12 to be finite and positive in both scans. **153,942 of 153,948** sites qualify. The narrower April scan supplies no matching profiles here. The [profile code](corroborate.py) uses the same endpoint transformation as the [three-scan experiment](clearance.md#matched-ct-controls).

| Shift, native voxels | Positive in both scans | Fraction |
|---:|---:|---:|
| -6 | 47,593 | 30.92% |
| -3 | 87,983 | 57.15% |
| 0 | 116,441 | 75.64% |
| +3 | 80,895 | 52.55% |
| +6 | 42,945 | 27.90% |

Only 55,005 sites have a strict maximum at the unshifted location in both scans. Spatially neighboring sites are correlated. Local contrast can remain strong after a layer jump.

## Reproduce the comparison and export

Prepare the [Trace pilot](contact.md#reproduce) first. Download the three PHerc. 139 archives from [Atlas Phase Unwrap v2.0.0](https://github.com/stephen-side/atlas-phase-unwrap/releases/tag/v2.0.0) into `phase` and the [Interleaf archive](https://interleaf-papyrus.yjd9g65nvj.chatgpt.site/Interleaf-Meshes.zip) into the working directory. [inventory.py](inventory.py) pins the three filenames and SHA-256 digests. The additional evaluation uses a large cache, a temporary directory for triangle partitions, a C++ compiler with OpenMP and distinct fresh output paths. It fetches registered grids, ATLAS shards, CT blocks and the registration as needed.

```sh
python3 -m pip install requests pyarrow imagecodecs pillow
export OPENBLAS_NUM_THREADS=1
python3 -m recto.winding.inventory extended/chart.npz inventory --build --fetch cache --atlas atlas --phase phase --interleaf Interleaf-Meshes.zip --trace TRACE --stages
python3 -m recto.winding.isolate extended/chart.npz review --bound inventory/bound.npy --tifxyz
python3 -m recto.winding.corroborate extended/chart.npz inventory/bound.npy contrast.json --fetch cache
python3 -m recto.winding.isolate_views review/candidate.tifxyz plots --chart extended/chart.npz --trace TRACE --fetch cache
```

Open `review/candidate.tifxyz` as a new segment in the native volume. To tighten the clearance use `--threshold 8` with `isolate` and a new folder. The figures and the profile comparison above use four voxels. Plotting checks the four-voxel XYZ digest.
