# Reconstruct a patch between corresponding curves

Use this when you can identify the **same side of one winding** at two or more places. Mark each curve across the sheet in the same order. Match lateral positions from curve to curve. Supply absolute XYZ in native voxels. If a guide leaves the sheet, the fit can follow it onto another winding.

[Inspect a complete PHerc. 211 example offline](review.md) or import it into VC3D on the matching native acquisition.

## Start with a real scan

Run from the [installed checkout](../README.md#try-it-on-real-ct). The short example generates two VC3D point collections from 18 published mesh positions on PHerc0800. It reads them back through the same command used for actual annotations.

```bash
python -m bench.click_example --cache cache --fetch --out output/clicks
```

Open `output/clicks/proposed.tifxyz` with the native acquisition named in `acquisition.txt`. A separate VC3D version 1 file, `review.json`, marks seven places to inspect. Load point collections in a separate workspace to avoid replacing live annotations. Check the same XY slice just above and below each marker. Follow the fibers through the region before accepting it. The CLI rereads the exported mesh and the example checks every marker against a saved vertex.

### Your own annotations

Use the [point converter](points.md) to create a guide file from matched clicks. If you have existing TIFXYZ geometry, `guides` reads selected vertices directly. These examples use 12 cells between successive guide rows and 3 cells between adjacent clicks, with nominal pitch 20 along both axes. `--stop` is exclusive.

```bash
scroll-layers guides --rim original.tifxyz --rows 0 12 24 36 \
  --start 0 --stop 73 --stride 3 --out curves.json
scroll-layers span --anchors curves.json --volume scan.zarr --fit register \
  --out proposed.tifxyz --review-points inspect.json --review-percent 20
```

If the guide file names a public acquisition, follow the [CT matching rules](method.md#match-the-ct-before-tracing) before using a local copy. A local `.npy` or level-zero Zarr array must have uint8 intensities in ZYX order. For a public Vesuvius Zarr URL add `--cache cache --fetch` on first use. A second run can omit `--fetch`. Use a new output directory. The output is a separate surface in the source coordinate frame. An empty fit exits with code 3 and writes no surface.

## PHerc0211 at a larger scale

```bash
python -m bench.wide_example --case 211-5s --cache cache --fetch --out output/large
```

The example verifies the public mesh, detaches five rows of landmarks, fits using CT and the landmarks alone, then reads the reference to score it. The result directory contains a scored `211-5s/surface.tifxyz`, a VC3D inspection queue, the intermediate grids and CT fingerprints. The diagnostic arrays include deliberately unfiltered estimates. Inspect only the TIFXYZ when evaluating a proposed addition to a working surface.

![Complete PHerc0211 region, reference, cubic and registered CT](../evidence/211-5s-overview.png)
![Central PHerc0211 fiber detail at one nominal voxel per pixel](../evidence/211-5s-detail.png)
![Two PHerc0211 XY intersections at identical voxel coordinates](../evidence/211-5s-xy.png)

On a **5.52 cm²** crop, 490 measured landmarks out of 16,060 positions give 14,166 covered reference cells out of 15,714. The cubic interpolant covers 8,236. The proposed output is one connected component of 15,339 cells, with 14,135 reverse matches and 327 distant cells. In the interior, beyond two pitches from a guide row, coverage is 88.42% against 39.94% for the spline. This is a development example. The landmarks came from the published surface. A person placing them from CT alone may have difficulty matching positions.

| Layout | Landmarks | Spline coverage | CT coverage | Reverse | Distant / proposed |
|---|---:|---:|---:|---:|---:|
| 211-5s | 490 | 52.41% | 90.15% | 92.15% | 327 / 15,339 |
| 211-7s | 686 | 67.21% | 91.21% | 92.90% | 197 / 15,406 |
| 211-7d | 1,029 | 67.99% | 91.63% | 93.76% | 192 / 15,396 |
| 211-wide | 196 | 56.21% | 93.44% | 96.54% | 0 / 3,378 |
| 211-short | 18 | 31.60% | 93.06% | 94.68% | 0 / 282 |

These five overlapping crops are a sensitivity study on one public segment. The seven-row dense case extends one column farther. Use `--case all` for every layout. For separation of inputs, run the same command with `--step prepare`, then `--step predict`, then `--step score` in the same new work directory. The [full scores](../evidence/revised/registered-0211.json) include hashes for each CT window.

## How the solver uses CT

A natural cubic surface through the landmarks defines a search region. For each gap, three paths advance from each end at four-voxel pitch. The tracer compares local directional intensity and gradient measurements, estimates the normal offsets of the two advancing surfaces and gives greater weight to the closer guide. A profile fit can adjust the estimate to align anisotropic texture. View candidate intersections in XY because agreement between paths alone cannot guarantee sheet identity.

- `--fit full` applies the whole offset correction. This is the original CLI default.
- `--fit none` stops after fusing the opposing walks.
- `--fit auto` uses end-curve texture and path disagreement to weight the correction.
- `--fit register` adds two passes of robust profile matching. The solver compares adjacent normal profiles on a three-times finer grid. A sparse least-squares system couples both mesh axes, penalizes curvature changes and fixes the endpoints. Every retained guide coordinate is restored exactly at float32 precision.

Missing CT, low contrast, inconsistent local orientation and unsupported components are removed. A finite set of probes cannot detect all holes in a volume. If using a masked native array, zero is treated as unavailable. Tiled windows cap memory while retaining overlap. Large deformation and ambiguous folds remain failure modes.

## Original 13 development regions

These two groups entered development at different times. Both were already known before adding registration. See the [five-region measurements](../evidence/revised/registered-first.json) and [eight-region measurements](../evidence/revised/registered-second.json).

| Region | cm² | Anchors | Spline | CT coverage | Reverse | Distant / proposed | Parts |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0009B-secondary | 2.76 | 297 | 56.14% | 89.45% | 91.07% | 175 / 9049 | 1 |
| 0800-small | 1.08 | 126 | 59.97% | 92.25% | 93.01% | 2 / 3563 | 1 |
| 0841-secondary | 2.46 | 232 | 27.75% | 51.02% | 68.20% | 582 / 5227 | 9 |
| 1203-large | 3.25 | 297 | 31.93% | 77.29% | 77.70% | 417 / 9069 | 1 |
| 1203-small | 1.27 | 126 | 40.75% | 65.86% | 67.24% | 352 / 3504 | 1 |
| PHerc0139-1 | 1.79 | 175 | 53.82% | 87.65% | 90.92% | 87 / 4990 | 1 |
| PHerc0139-2 | 1.83 | 175 | 42.15% | 82.60% | 85.40% | 150 / 4985 | 1 |
| PHerc0306B-1 | 1.55 | 175 | 69.87% | 93.19% | 95.45% | 7 / 5053 | 1 |
| PHerc0306B-2 | 1.56 | 175 | 71.01% | 88.89% | 90.60% | 94 / 5075 | 1 |
| PHerc0343-1 | 1.52 | 175 | 41.67% | 65.99% | 73.39% | 388 / 4615 | 1 |
| PHerc0814-1 | 1.27 | 126 | 35.14% | 85.19% | 95.38% | 9 / 3201 | 2 |
| PHerc1447-1 | 1.59 | 175 | 30.54% | 54.21% | 61.47% | 801 / 4503 | 1 |
| PHerc1447-2 | 1.58 | 175 | 47.09% | 81.19% | 81.23% | 203 / 5172 | 1 |

Over 23.50 cm² of reference surface, the 13 tests supply 2,429 of 74,509 vertices. Pooled CT coverage is 56,431 / 72,576 cells versus 33,428 / 72,576 for cubic interpolation. The solution contains 68,006 faces, including 3,267 at least eight voxels away and zero detected irregular faces. These are counts pooled across crops. Larger crops contribute more cells.

Coverage uses each reference face center and a closest point on the proposed bilinear surface. The distance threshold is four voxels and the oriented normal cosine threshold is 0.8. Reverse exchanges the two surfaces, with only proposed face centers in the denominator. Distant counts include all distances of at least eight voxels, regardless of orientation. Missing reference coverage stays in the denominator. These are geometric measurements, with no inference about ink or character legibility.

### Regions worth inspecting

Selected after scoring. Each view is centered geometrically. The two XY planes pass through fixed reference indices offset by five rows and six columns from the center. All three columns use the same raw intensities, coordinates and linear display window. The rectangle locates the detail. The surface panels sample the measured CT at the bilinear mesh, without sharpening, depth projection or gap filling.

**PHerc0139, region 2.** At the lower XY plane the cubic interpolation between curves falls into a gap. CT recovers much of the reference path. Some faces were withheld, and 150 of 4,985 proposed cells remain distant.

![PHerc0139 overview](../evidence/PHerc0139-2-overview.png)
![PHerc0139 detail](../evidence/PHerc0139-2-detail.png)
![PHerc0139 cross sections](../evidence/PHerc0139-2-xy.png)

**PHerc1447, region 1.** There are 801 distant faces among 4,503 predictions. Two apparently reasonable cross sections can conceal serious problems elsewhere on the patch. Inspect the complete surface, including holes and remote contacts.

![PHerc1447 overview](../evidence/PHerc1447-1-overview.png)
![PHerc1447 detail](../evidence/PHerc1447-1-detail.png)
![PHerc1447 cross sections](../evidence/PHerc1447-1-xy.png)

## Review points

The queue ranks nonempty 3 × 3 tiles by a local disagreement and strain score. It exports one surface vertex near the center of each selected tile. In the 13 development cases, inspecting the first 20% of occupied tiles in each crop would include 1,683 of 3,267 distant faces in 1,591 of 7,926 tiles. A uniform choice of the same tile counts has expectation 655.6 distant faces. See [all inspection budgets](../evidence/revised/review-tiles.json). This simulated test measures localization. Human detection rate and time savings remain unmeasured.

## Reproduce the comparisons

Install the review extra (`python -m pip install -e '.[review]'`) and set `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1` in your environment. Allocate several GiB for each complete crop. The commands for `guide_check` verify every saved metric and report bitwise array agreement separately. A difference in elapsed time has no effect on a comparison.

```bash
python -m bench.span_predict --cache cache --guides regions/first/guides.json \
  --fit register --fetch --out output/first
python -m bench.guide_check --study first --cache cache --run output/first --fetch
python -m bench.span_predict --cache cache --guides regions/second/curves.json \
  --fit register --fetch --out output/second
python -m bench.guide_check --study second --cache cache --run output/second --fetch
python -m bench.wide_example --cache cache --case all --out output/layouts --fetch
python -m bench.guide_check --study wide --cache cache --run output/layouts
python -m bench.guide_panels --study wide --case 211-5s --cache cache \
  --run output/layouts --out images/211-5s --split --fetch
```

For the other panels set `--study second --run output/second` and use either case name above. Install Pillow and DejaVu Sans for the figures. Omit `--split` to render a single larger image, supplying a new PNG filename. The scans and derived illustrations carry their [source credits and reuse terms](../DATA_SOURCES.md).
