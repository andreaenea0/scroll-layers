# Where does the connected chart leave existing meshes?

[Generate the chart](unroll.md) · [Measured results](clearance.json) · [Distance code](clearance.py) · [Cross-scan code](corroborate.py) · [Credits and licenses](../../DATA_SOURCES.md)

Of the 219.71 cm² in the PHerc. 139 proposal, **40.26 cm²** stays more than four T2 voxels from the triangles of 38 registered grids and 1,178 eligible ATLAS-15k patches, using a conservative lower bound across each complete quad. The largest connected such patch measures **14.19 cm²**.

We used that largest patch to ask a second question. Does the proposed surface track a transition into denser material when viewed in other CT acquisitions? Across **139,286** positions with complete positive intensity profiles in all three scans, **101,917 (73.17%)** show the expected contrast in all three. Moving three voxels inward gives 52.47% and moving three outward gives 44.95%. The original position beats every shifted position in all three scans at just **44,561 (31.99%)** sites.

These are two different checks. Distance from a catalog can indicate an untraced region, an offset relative to an existing trace or an error. CT contrast can stay positive after a sheet switch. Neither check identifies a numbered winding, proves a new physical surface or establishes a reading.

## Clearance over entire triangles

| Clearance, native voxels | Complete cells | Total cm² | Components | Largest cells | Largest cm² |
|---:|---:|---:|---:|---:|---:|
| >4 | 11,163,705 | 40.25533 | 10,794 | 3,877,653 | 14.19315 |
| >6 | 9,479,627 | 34.40248 | 6,570 | 3,610,690 | 13.26587 |
| >8 | 7,944,141 | 28.98870 | 6,157 | 3,243,649 | 11.98922 |
| >12 | 4,873,687 | 18.00533 | 4,671 | 1,771,067 | 6.72840 |

The inventory includes every complete quad from **w023 through w059**, the registered title segment, and every eligible PHerc. 139 patch of the pinned [ATLAS-15k dataset](https://huggingface.co/datasets/Qualzz20/ATLAS-15k/tree/fabd0c5496d5584a5f4c5783ee60d471198e182f) in this acquisition. It includes duplicate and inconsistent regions. We did not remove matches that would count against the proposed chart. Other public or private work may overlap.

For each complete quad, split along the upper-left to lower-right diagonal. Use [point-to-triangle distance](clearance.cpp), including the interior and all edges. The search caps distances at 24 voxels, uses 24 voxels of z padding on both sides of each 192-slice slab and rounds down to 1/1024 of a voxel. Let D be the longest of the four edges and that diagonal. Subtract D/√3 from the minimum of the four distances, subtract another 0.00001 voxel, floor again at the same precision and clamp at zero. Threshold this lower bound, then find edge-connected components.

**Why subtract D/√3?** For a point p in a triangle with vertices vᵢ and barycentric weights λᵢ, the weighted mean of |p − vᵢ|² is the sum over pairs i < j of λᵢλⱼ |vᵢ − vⱼ|². The pair weights sum to at most 1/3. At least one vertex is therefore within D/√3 of p. Distance to the reference surface can decrease by at most that amount. This margin can discard valid regions, especially in coarse cells. It works in native coordinates before the optional float32 TIFF export.

## Matched CT controls

Sample the diagonal midpoint of every fourth row and column of cells in the largest >4 component, starting at index zero in the full grid. The normal is the normalized cross product of the two diagonals, oriented outwards. For each shift, take the mean of five intensities centered at +1.5 voxels and subtract the mean of five centered at −4.5 along the normal. Sample every 0.5 T2 voxel. Positive contrast indicates denser material on the outward side.

| Shift, T2 voxels | T2 mean contrast | January | April | Positive in all three | Above 15 in all three |
|---:|---:|---:|---:|---:|---:|
| −6 | −14.245 | −11.006 | −10.803 | 29,757 | 18,294 |
| −3 | 11.245 | 12.641 | 26.925 | 73,078 | 57,424 |
| 0 | 37.891 | 33.811 | 47.095 | 101,917 | 89,226 |
| +3 | 8.944 | 5.625 | 3.084 | 62,612 | 50,188 |
| +6 | −29.201 | −27.241 | −39.541 | 25,248 | 16,154 |

Means use all valid positions in the corresponding scan. Joint counts use the same common 139,286 positions. Of 242,524 sampled sites, 242,504 were usable in T2, 242,517 in January and 139,298 in April. We require positive finite samples across all 49 offsets from −12 to +12. T2 and January together give positive contrast at 177,892 of 242,497 paired sites. The narrower April volume excludes much of the patch. Sites are spatially correlated.

The surface graph uses the public T2 M7 predictions. We sampled raw T2 and separately acquired January and April volumes after tracing. January uses the released inverse thin-plate transformation at the two ray endpoints, then linear interpolation between them. The 2.399 µm acquisition is sampled at 4.798 µm. April uses the [physical-audit affine](fine.py) at 4.516 µm in the 1.129 µm acquisition. Registration, threshold choice and local orientation affect these diagnostics. This is an exploratory test on a selected region.

## Reproduce

First perform the [27-slab reconstruction](unroll.md#run-it). The two checks below use public evaluation data and need much more disk space and network traffic than the M7-only trace. Use separate new output paths, a Linux compiler with OpenMP and the same frame throughout. The evaluation downloads five pinned Parquet shards, registered meshes, raw CT chunks and the released transform. A local replay reproduced all 95 million lower-bound entries bit for bit.

```sh
python3 -m pip install requests pyarrow imagecodecs
export OPENBLAS_NUM_THREADS=1
python3 -m recto.winding.clearance full/chart.npz distances --build --fetch ../cache --atlas ../atlas
python3 -m recto.winding.corroborate full/chart.npz distances/bound.npy contrast.json --fetch ../cache
```

The evaluations do not feed information back into the trace.
