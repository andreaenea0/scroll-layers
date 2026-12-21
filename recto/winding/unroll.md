# Trace several turns of PHerc. 139 with no input meshes

[Extended run to loss of support, 306.54 cm²](extended.md) · [Inspect and exclude an uncertain contact](contact.md)

In the 27-slab run below, the largest connected result spans **8.998 turns** and contains **219.71 cm²** of proposed papyrus surface. One command produces a TIFXYZ review mesh from the public M7 prediction on a CPU. Use this to explore places where neighboring meshes do not exist. You can also keep the compact radius array to check proposals against other tracers.

**What the area means.** It sums the triangles in one connected grid after filtering. There are holes, and multiple paths can run through a contact between layers. The grid overlaps published surfaces. Its area measures the size of the proposal. We have neither verified a complete continuous physical sheet nor measured 219.71 cm² of new coverage. This is a geometric result with no text interpretation.

[Check clearance from 38 meshes and 1,178 patches](clearance.md) · [Test the largest separated patch in three CT acquisitions](clearance.md#matched-ct-controls)

## Run it

From the repository root on Linux with Python 3.10+ and a C++17 compiler, use a fresh output directory. Reserve several GB of RAM. A first run can spend most of its time fetching M7 blocks. The reconstruction needs no raw CT, reference meshes, hand marks, neural training or GPU.

```sh
python -m pip install -r recto/flow/requirements.txt
python -m recto.winding.unroll pilot --build --fetch ../cache --slabs 2 --tifxyz
python -m recto.winding.unroll full --fetch ../cache --slabs 13 --tifxyz
python -m unittest -v recto.winding.test_unroll
```

Open `candidate.tifxyz` in the output directory against the **9.362 µm** acquisition `20250728140407` of PHerc. 139. Use a separate segment. A viewer needs about 1.15 GB just for the full XYZ arrays. To work with smaller data, run the pilot or omit `--tifxyz` and use `chart.npz`. No original segment is edited.

For a complete local copy of [the sparse M7 Zarr](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0139/representations/predictions/surfaces/20250728140407-surface-20260413222639-surface-m7-L0-th0.2.zarr/0/.zarray), replace `--fetch ../cache` with `--offline ../cache --m7 /path/to/complete.zarr`. Missing chunks in an explicitly supplied Zarr count as zero. For a partially downloaded cache, omit `--m7` and use `--fetch`. The latter checks S3 responses for explicit missing keys.

## Replay

[Measured sizes, area and SHA-256 digests](unroll.json) · [Graph](turns.cpp) · [Sampling and growth](polar.py) · [Export](unroll.py) · [Tests](test_unroll.py)

| Slabs | Inclusive sampled z | Vertices | Complete quads | Area | Largest component after six erosions |
|---|---|---:|---:|---:|---:|
| 5 | 4608–5566 | 16,410,150 | 16,247,396 | 56.36706 cm² | 14,786,748 quads |
| 27 | 2496–7678 | 63,149,696 | 62,288,307 | 219.71010 cm² | 52,056,999 quads |

The pilot lies inside the full result. A local replay took 49.65 seconds for five slabs without TIFF output and 177.56 seconds for 27 including TIFF output. Both used complete local M7, excluding build and network time. These single-run timings describe one machine. We compared every half-voxel radius to the development run. Both arrays were identical. Reading back all three full TIFFs also reproduced the original interleaved XYZ digest.

A connected component consists of complete quads joined by **edges**. Removing six boundary layers with a four-neighbor erosion still leaves a single component spanning 8.995 turns in the full result. It can wind around holes at different heights. This span says nothing about whether one horizontal row crosses nine turns uninterrupted.

## How to inspect a point

`chart.npz` stores a signed 16-bit `radius2` array with -1 for missing, the first z, a signed angular offset and the XY center. Each angular column is 1/4096 of a turn. Native XYZ is recovered without a fitted parameterization.

```python
import numpy as np
from recto.winding.unroll import xyz

with np.load("full/chart.npz") as a:
    row = (5152 - int(a["z0"])) // 2
    q = xyz(a["radius2"], int(a["z0"]), int(a["start"]), a["ctr"], row, row+1)
    print(q[0, 5600])
```

Inspect columns **5450–5650** near z **5110–5172**. A second tracer, [HerculeX Trace 1.6](https://github.com/adambetka2/HerculeX/tree/d1d5c6cf2c4ebc9788efed03323bdba34d4bea52), follows a different branch there. Local CT profiles can favor different branches at different heights. Keep this region under review even though the polar order checks pass.

## Method and limitations

1. **Start in a favorable belt.** We selected z 4992 and center (3100, 3450) during development on this scroll after surveying multiple heights and consulting its public geometry. The fixed pilot is a demonstration. It is not a held-out test of automatic axis selection. For the seed, sample every second height in one 192-slice slab at radial distances 240–2000. Cross-correlate neighboring angular profiles at six heights in windows of 40 voxels. Use that motion estimate over radii 520–1800.
2. **Link detections, including the seam.** Each isolated run at or above 128 on the 8-bit prediction contributes its center if it is at most nine voxels wide with at least three empty samples on each side. The graph processes links in order of gap, run width and motion residual. Joining at the angular seam changes the integer turn. A merge cannot put two runs on the same turn and ray, reverse the expected order, or leave less than six radial voxels per turn between repeated visits.
3. **Grow from overlap.** Keep the two largest patches of the most populous graph after rejecting jumps. Initially they are separate. Move up and down by 192 slices, remeasuring eight shared rows and pinning exact run centers. Each step samples a 461-voxel radial interval centered on a smoothed envelope of the overlap. Only regions connected across that overlap survive. The two seed regions connect through other heights.
4. **Filter the assembled surface.** Reject endpoints of axial jumps over two voxels or angular jumps over four, and cells with triangle normal cosine below 0.1. Test the order again across all visits. The 27 slabs had 5,395 steep edges, 25 bad cells and zero order violations before final selection. Take the largest edge-connected component of valid quads. Keep only the vertices it uses.
5. **Measure it.** Split each quad along the upper-left to lower-right diagonal. Sum the triangle areas in physical units. The nominal TIFXYZ scale is 0.5 grid samples per voxel. Angular spacing in XYZ depends on radius. The chart is neither an isometric flattening nor a corrected ink layer.

A fixed axis works poorly on strongly folded or eccentric material. Links can still change physical sheets near contacts. Gaps, missing M7 runs and the angular extent of the seed limit growth. A full virtual unrolling needs independent checks on material continuity and on whether the surface is suitable for ink sampling.

[Data attribution and terms](../../DATA_SOURCES.md) · [Other PHerc. 139 experiments](README.md)
