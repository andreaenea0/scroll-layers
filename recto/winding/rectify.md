# Rectify a TIFXYZ at physical scale

[CPU solver](paper.py) · [Refinement](relax.py) · [Inverse map](raster.cpp) · [CT sampling](rectify.py) · [Tests](test_paper.py) · [Data sources](../../DATA_SOURCES.md)

If a column is a constant angle around a scroll, its physical width varies with radius. Stretching the grid to a rectangle changes fiber spacing. Rectify lays out the original 3D triangles in a plane, then samples the original faces at a regular spacing in voxels. It writes a new TIFXYZ, a map back to the scan, and optionally the measured CT at 17 depths.

## Use it

Use a **complete rectangular crop** with isotropic XYZ voxel coordinates, positive positions, a consistent orientation and `meta.json` with `scale` and `volume`. An input with missing vertices is rejected. For example, start from [the three PHerc. 139 windows](windows.md#extend-in-height). Run on Linux in the repository root with Python 3.12 and a C++17 compiler.

```sh
python3 -m pip install -r recto/flow/requirements.txt
python3 -m recto.winding.rectify strips/window-00.tifxyz page --build
python3 -m recto.winding.rectify strips/window-00.tifxyz measured --layers PHerc0139 --fetch cache
```

Open `page/review.tifxyz` as a new segment on the same scan. Check the source sheet in XY at contacts and the ends of the strip. Only the command with `--layers` needs CT. It accepts a [listed acquisition](disk_ct.py). Use `--offline cache` to reuse a local cache.

* `uv.npy` gives the floating output (column, row) for every original vertex. A step of one in the output raster spans one native voxel by default. Change it with `--pitch`.
* `review.tifxyz` contains the 3D sample position for each output pixel. The exterior has value −1. Use `valid.npy` to select the footprint. A new triangle through adjacent output samples may cut a corner of the original piecewise-linear surface. Use the original triangles for precise geometric measurements.
* `normals.npy` gives the unit sampling direction. It comes from smoothed input tangents, horizontal crossed with vertical. Our polar windows face outwards. For other orientations, check which side points out and use `--flip` to reverse the sampled direction.
* `layers.npy`, when requested, is a 17 × height × width uint8 tensor of trilinear CT samples at +7.5 through −8.5 voxels, in steps of −1 along the normal. Mask the exterior and check the raw acquisition mask before interpreting the samples.
* `report.json` includes the source and output coordinate digests, counts, the maximum UV round-trip error in voxels, and the distortion of the original, affine and fitted maps.

The program expects a new output directory. Very large scans should be cropped before use. The default raster limit is 12 million pixels. The solver rejects folds and intersecting boundaries. It does not repair jumps between sheets.

## Why this is fast

Split every cell along the upper-left to lower-right diagonal. Each triangle has two axis-aligned edges in the source grid. Their original 3D inner products give a 2 × 2 metric G. A local step fits a rotation times the positive square root of G. A global least-squares step integrates the resulting two edge vectors for both triangles. An outer edge has one contribution, an interior edge two. With half weights at the boundaries this becomes a reflected Poisson problem, solved by a type-I cosine transform on each axis.

Eight local and global updates initialize twelve L-BFGS updates of the area-weighted symmetric Dirichlet energy. A cosine solve applies an approximate inverse Hessian. This avoids assembling and factoring a general sparse system. The fit checks for inverted triangles. Before CT sampling we test for boundary intersections, invert by barycentric coordinates, check for conflicting samples and map every pixel back to UV. No texture is inferred or filled in.

## Development measurements on PHerc. 139

We used the top three [solid rectangles](windows.md) from nine 192-slice blocks starting at 13824, then the same command with three blocks each at 4992, 960 and 17856. Only one rectangle qualified at 960. Ten grids contain 4,765,274 original triangles with a summed area of 7.376 cm². These are geometric candidates from development data. They are not verified new sheet area.

For each triangle, let the two principal stretches be the singular values of its map from intrinsic 3D coordinates to the plane. We weight by original 3D triangle area. The first column measures the root mean square of the natural log of both stretches. The second requires both stretches between 0.9 and 1.1.

| Map | RMS log stretch ↓ | Area within 10% ↑ | Area ratio, flat / 3D |
|---|---:|---:|---:|
| Declared pitch of two voxels | 0.214582 | 19.94% | 1.13254 |
| One affine map from the mean triangle metric | 0.129979 | 36.63% | 1.01949 |
| Rectify | 0.017673 | 99.85% | 1.00018 |

All ten grids improved over the affine fit. Across 8,416,337 mapped samples the largest forward/inverse mismatch in double precision was below 1e-9 voxel. A small mismatch checks the implementation. It says nothing about a trace being on the right papyrus layer. On the first three windows, 3,653,565 of 3,653,593 sampled positions had nonzero raw values at all 17 depths. This is a coverage check only.

### Compare with stock libigl

Run the [paired comparison](compare_slim.py) on the same ten inputs. Use the windows command for the three additional regions with output directories named below.

```sh
python3 -m pip install libigl==2.6.1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
for start in 4992 960 17856
do
  python3 -m recto.winding.windows "block-$start" --survey survey --start "$start" --blocks 3 --count 3 --fetch cache
done
python3 -m recto.winding.compare_slim strips/window-*.tifxyz block-4992/window-*.tifxyz block-960/window-*.tifxyz block-17856/window-*.tifxyz
python3 -m unittest recto.winding.test_paper
```

The test takes the central 80 × 80 vertices of each input. Rectify took **0.401 s total** for the ten fits and stock libigl SLIM took **39.575 s** with 50 iterations. Area-weighted RMS log stretches were 0.01401335 and 0.01401334. The largest absolute difference per crop was below 5e-8. Two crops are nearly developable. Both codes use the same positions and triangles. The timing includes initialization and optimization for each method and excludes file I/O, common validation, CT, rasterization, compilation and scoring. This was one CPU run. Use `--side 0` for full grids.

[VC3D Flatboi](https://github.com/ScrollPrize/villa/blob/728f25be9a086c530cfaed82836b3da0036dc1db/volume-cartographer/libs/flatboi/flatboi.cpp) uses the same symmetric Dirichlet energy with a grid initialization and zero soft boundary penalty. Its [patched solver and parallel backend](https://github.com/ScrollPrize/villa/blob/728f25be9a086c530cfaed82836b3da0036dc1db/volume-cartographer/libs/flatboi/CMakeLists.txt) differ from the stock Python wheel measured here. No VC3D speedup is implied.

## External evaluation plan

[Results for all 111 pairs on 28 scrolls](atlas-fit.md) · [Per-crop data](atlas-fit.csv)

This section fixes the [ATLAS-15k test](atlas_fit.py) before evaluating the solver on those crops. Several ATLAS surfaces have been used in earlier work on other tasks. This is a transfer check on public external meshes, with no claim that the scrolls are unseen. Our development rectangles are excluded.

1. Use [Qualzz20's ATLAS-15k](https://huggingface.co/datasets/Qualzz20/ATLAS-15k/tree/fabd0c5496d5584a5f4c5783ee60d471198e182f) at the pinned revision in [sources.py](../../bench/sources.py). Require the prize flag and the open-data S3 bucket. Keep the 80 × 80 fully positive, finite square nearest each grid center, breaking ties in row-major order. Count missing squares separately.
2. Within each scroll take up to four eligible crops by smallest SHA-256 of the item ID, with shard and row as tie breakers. Keep failures. Alternate the order of methods. Use the same triangle diagonal. Run Rectify defaults against libigl 2.6.1 SLIM with nominal pitch two, no soft penalty and checkpoints at 5, 10, 20 and 50 steps.
3. Primary comparison uses total measured fit seconds across paired successes and area-weighted RMS log stretch at 50 steps. Report all four checkpoints, counts, worst changes, per-scroll results and failures. Check whether Rectify takes less total time and whether absolute aggregate RMS log stretch differs by at most 0.0001. Measurements concern the fidelity of a flat map to supplied XYZ triangles. No ink model or ground truth about layer identity enters the comparison.

```sh
python3 -m pip install pyarrow==21.0.0
python3 -m recto.winding.atlas_fit trial --atlas atlas-cache --fetch
```

The full dataset needs about 9 GB of local cache. Omit `--fetch` to use only an existing cache. Each output JSON records the shard, row, crop, digest and numerical measurements for one pair.
