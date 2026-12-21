# Which branch goes through the contact?

[Extended PHerc. 139 chart](extended.md) · [all component counts](contact.json) · [analysis](contact.py) · [input crops](peers.py)

At z near 5152 in acquisition `20250728140407`, our grid and HerculeX Trace follow different paths. HoloLock finds both. A connected HoloLock component extends from the shared region much farther along the **Trace** choice. Treat this part of our grid as disputed. We provide three ways to remove it before review.

| Native z | Scroll Layers, turquoise | HerculeX Trace, amber |
|---:|---|---|
| 5072 | ![Chart at 5072](../../evidence/fork-5072-chart.png) | ![Trace at 5072](../../evidence/fork-5072-trace.png) |
| 5152 | ![Chart at 5152](../../evidence/fork-5152-chart.png) | ![Trace at 5152](../../evidence/fork-5152-trace.png) |
| 5172 | ![Chart at 5172](../../evidence/fork-5172-chart.png) | ![Trace at 5172](../../evidence/fork-5172-trace.png) |

These are the same raw CT slices at identical contrast and position. The upper left is (1789, 4076). The overlays use radii sampled at angular columns 5400–5700. We leave gaps where a position is missing or the radius changes by more than four voxels in one step. The comparison is exploratory and the location was chosen because of the disagreement.

## What the three tracers agree on

Run [HerculeX Trace](https://github.com/adambetka2/HerculeX/tree/d1d5c6cf2c4ebc9788efed03323bdba34d4bea52) on 192 axial slices beginning at z = 4992. The pilot has 329 pieces with 385 connected components of complete cells. Its largest piece, `piece-0000`, measures 8.37 cm² and spans 6.56 turns in its own winding coordinate. The 77.10 cm² total across pieces includes multiple layers and possible overlaps. Its input box and sampling differ from ours.

Intersect its triangles with angular rays at the 96 native heights used by our chart. Use a single winding offset of 11 for the entire slab, selected for agreement. Across **2,397,380** common radii, **2,057,394** agree to two voxels. Median absolute difference is 0.244 voxels. The 90th percentile is 16.725. Matching winding origins to maximize overlap makes the overall agreement optimistic.

Now restrict both paths to the same 384 × 384 × 192 crop used to run [HoloLock 0.5.1](https://github.com/HassamGani/hololock/tree/d869f6392206efa13490831710f83812fcf1c75e). The crop starts at XYZ (1814, 4112, 5044). Between chart columns 5410 and 5680, 7,552 rays have both positions inside. Of these, 3,159 agree to two voxels and 4,222 are at least eight voxels apart. Each of the latter rays can match any of 53 HoloLock exports within two voxels. Our path matches 3,775 and Trace matches 3,955. **Both paths match on 3,563 rays.** Proximity to the union alone is weak evidence here.

## Keep the component identity

Split each HoloLock export into edge-connected sets of complete cells. Intersect their triangles with the same rays. For the agreed side require column ≥5630 and agreement to two voxels between the two paths. For the disputed side require a gap of at least eight voxels. Count matches within two voxels separately for each component. The earlier subset uses columns below 5600.

| Component 1 of export | Shared side, both paths | Disputed, chart | Disputed, Trace | Earlier, chart | Earlier, Trace |
|---|---:|---:|---:|---:|---:|
| `PHerc0139_011_w+15` | 442 | 0 | 3,882 | 0 | 3,801 |
| `PHerc0139_023_w+15` | 0 | 3,531 | 0 | 3,508 | 0 |
| `PHerc0139_029_w+15` | 867 | 140 | 0 | 0 | 0 |
| Eligible rays | 1,605 | 4,222 | 4,222 | 3,961 | 3,961 |

The main component covering our disputed path does not reach that shared side. A shorter one does, close to the split. This is a reason for caution. The three methods share the M7 prediction, and a connected component can itself switch layers. None provides a manual label of the correct physical path. All component counts are in [contact.json](contact.json), with chart first and Trace second in each pair.

## Remove the uncertain part

After the [extended run](extended.md#grow-from-the-seed), use one option per fresh destination. The source stays intact. The optional export is the largest connected remainder.

```sh
python3 -m recto.winding.isolate extended/chart.npz safer --cut contact --tifxyz
```

| Cut | Removed chart vertices | Retained cm² | Span in turns | Span after six erosions |
|---|---|---:|---:|---:|
| Original | None | 306.54009 | 8.998 | 8.995 |
| `contact` | Columns 5450–5650, 5044 ≤ z < 5184 | 306.50064 | 8.998 | 7.899 |
| `sector` | Columns 1595–5650, 4992 ≤ z < 5184 | 305.17851 | 8.998 | 7.899 |
| `prefix` | Every column through 5650 at all heights | 253.54616 | 7.618 | 7.615 |

The local cut barely changes area. It reduces the angular extent of the largest erosion-resistant component by about 1.10 turns. Use `prefix` if review requires omitting the whole preceding portion. The cuts are sensitivity tests. They cannot certify the remaining material.

## Reproduce

From the repository root install the [tracer dependencies](unroll.md#run-it), Pillow and imagecodecs. Run the [extended chart](extended.md#grow-from-the-seed). Use a separate checkout of the two pinned projects linked above. Compile Trace in the HerculeX checkout with OpenMP, libtiff and json-c headers and put the executable on your PATH. Install HoloLock in the environment used for its command.

```sh
cc -std=gnu11 -O3 -fopenmp -Iunroll/winding/threads_cuda unroll/trace.c unroll/trace_tiles.c unroll/winding/level_solver.c unroll/winding/sheet_flattening.c unroll/winding/scroll_axis.c $(pkg-config --cflags --libs json-c libtiff-4) -lpthread -lm -o trace
```

Back in Scroll Layers, generate the two inputs. The Trace pilot by itself uses about 2.3 GB of uint8 M7 samples. For [inventory clearance](extended.md#reproduce-the-comparison-and-export), stop after the Trace command. HoloLock is only needed for the component comparison.

```sh
python3 -m recto.winding.peers INPUT --fetch cache
OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4 trace --surface INPUT/pilot.npy --box 4992:5184,1722:5178,1372:4828 --axis INPUT/axis.json --curl -1 --sample PHerc0139 --scan 20250728140407 --voxel 9.362 --stride 8 --out TRACE
python3 -m hololock.cli unwrap --input-npz INPUT/contact.npz --meta-json INPUT/contact.json --scroll PHerc0139 --voxel-um 9.362 --max-export 1200 --out-dir HOLO
c++ -O3 -std=c++17 -fPIC -shared -DMEASURE_OUTPUT_MESH recto/stack/atlas.cpp -o recto/stack/output_hits.so
python3 -m recto.winding.contact extended/chart.npz TRACE HOLO contact.json
```

[Input hashes](extended.json) · [recreate the overlays](extended.md#reproduce-the-comparison-and-export) · [data attribution and terms](../../DATA_SOURCES.md)
