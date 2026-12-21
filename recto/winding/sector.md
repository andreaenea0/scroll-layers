# One-point PHerc. 139 sector

[Trace a sector](sector_point.py) · [Test code](sector_test.py) · [61 site scores](sector-results.csv) · [Earlier three-block method](anchor.md) · [Other scrolls](disk.md)

## Extract a local surface

Point to one voxel on PHerc. 139 in acquisition `20250728140407`. The program reads a small sector from M7 around that location. It does not need a registered mesh, the whole scroll or a survey folder. Add `--layers` to sample the CT volume for a reader.

```sh
python3 -m pip install -r recto/flow/requirements.txt
python3 -m recto.winding.sector_point point --xyz 4187 2743 4471 --build --fetch cache --layers
```

Open `point/review.tifxyz` as a separate review segment in VC3D on this volume. This example produced a single connected grid with 50,101 valid vertices and 49,637 complete quads. The nearest vertex was 1.31 voxels from the supplied point. We reread all three TIFFs and checked XYZ digest `d5dc4fc6912ab7535fc74a67e2fc4b01abec14b37781aee4511a33bf3797f712`. The example has a full 384 × 384 sampling mask. That only establishes sample availability.

The output includes `support.npy` on the exported grid. Zero means absent. One marks a direct M7 match **before smoothing**. Values between two and ten indicate a gap bridged by one to nine steps. Of the 50,101 vertices above, 49,644 began on matched bands. With `--layers`, `layers.npy` contains 17 raw uint8 CT planes, `valid.npy` the sampling mask, and `sampling.npz` the sample positions and normals. As in the previous tracer, height is sampled every two voxels and the angular pitch varies with radius.

**Where to be careful.** The seed selects the nearest usable band within 13 voxels. A priority queue propagates depth and two slopes, penalizing mismatched or broad bands, extended gaps and the most costly crossing so far. We smooth over eight voxels, trim steep jumps and folded cells, then keep one edge-connected patch near the seed. A single valid component can still jump onto a neighboring layer. Inspect the patch in the original CT before merging or extending it. The radial model cannot handle all folds or the ends of the volume. The code rejects a sector outside the volume.

## What changes on known ink windows?

These are development comparisons on 61 previously used windows. Both methods start with one known XYZ point. The [earlier study](anchor-results.md) tested a sampler change at fixed geometry. This experiment changes both the tracer and its smoothing. Both use the same Reader V4 weights, sampling convention, annotation locations and supervision masks. Missing predictions rank last within an accepted window. A declined window has no AP. We report paired means and coverage separately.

| Windows | Accepted before → now | Mean AP on common windows | Wins |
|---|---:|---:|---:|
| Original 30 | 27 → 30 | 76.94% → 87.04% | 22/27 |
| Further 12 native | 12 → 12 | 73.21% → 83.12% | 8/12 |
| Further 19 transferred | 16 → 18 | 67.85% → 73.31% | 10/16 |
| **All 61** | **55 → 60** | **73.48% → 82.19%** | **40/55** |

Supported lookups on the common windows increased from 3,466,999 to 4,113,634. On all 60 accepted sectors mean average precision (AP) is 81.69%, with 4,447,959 supported lookups among 4,537,492 supervised pixels. Counting declined windows as zero gives 66.25% and 80.35% over all 61. The new tracer recovered sites 13, 21, 24, 44 and 45, and still declined 50. AP fell at 15 sites, including 38–42.

On the 30 accepted windows with a full-mesh control, the sector gets 77.63% AP versus 81.36% using the entire registered mesh. The latter uses direct position lookup. Reader training may include these labels. Some supervision points map to the same reader pixel. A high AP can coexist with geometric errors or signal from a neighboring layer. These results do not demonstrate a new reading.

## Geometry checked separately

We intersected the actual triangles along normals to the registered surface. Each window contributes an 81 × 81 grid at four-pixel spacing over ±160 pixels. This includes the central landmark and unsupervised positions. We require absolute incidence cosine ≥ 0.6 within ±24 native voxels and use the closest hit. All 400,221 probes remain in the denominator, including declined sites.

| Registered normal check | Three blocks | Sector |
|---|---:|---:|
| Within 1 voxel | 157,332 | 200,225 |
| Within 2 | 236,468 (59.08%) | 300,093 (74.98%) |
| Within 4 | 276,732 | 354,805 |
| Over 8 through 24 | 7,104 (1.78%) | 13,314 (3.33%) |
| Missed, rejected or beyond 24 | 107,201 | 15,198 |

The sector increases the two-voxel count in 53 windows. It also exposes more large errors. Site 31 has 2,474 of 6,561 probes over eight through 24, even though its AP is 98.48%. The nearest-hit check cannot certify winding identity. A large offset could reflect geometry, registration, or a switch to an adjacent sheet.

## Repeat the comparison

Follow the [earlier setup](anchor-plan.md#run) for public native and aligned labels and Reader V4. The comparison needs the reusable **uncropped** survey for the earlier method. The standalone command above does not. Use a C++17 compiler and run from the project root.

```sh
c++ -O3 -std=c++17 -fPIC -shared -DMEASURE_OUTPUT_MESH recto/stack/atlas.cpp -o recto/stack/output_hits.so
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2
python3 -m recto.winding.sector_test scores --survey survey --build --fetch cache \
  --labels datasets --weights reader-v4.pth
```

Omit both label and weight arguments for geometry alone. The code reports intersections in the same order as the seven geometry columns for each method in the CSV. The last counts distinct hits within eight voxels separated by more than 0.05. It computes the sector reader scores. The earlier smooth AP and reference AP come from the [original](anchor-original.json) and [additional](anchor-results.json) releases. Empty cells indicate declines or unavailable controls. See [credits and reuse](../../DATA_SOURCES.md).
