# Trace the surfaces in a PHerc. 1447 volume on CPU

[External scores and area controls](fan-results.md) · [Paired CT views](fan-panels.md) · [Source](fan.py) · [C++ graph](fan.cpp) · [Evaluation protocol](fan-plan.md) · [Credits and licenses](../../DATA_SOURCES.md)

Start with the public M7 prediction for a **13.27 × 8.85 × 8.85 mm** region of PHerc. 1447 and get TIFXYZ grids you can review in VC3D. No seed, known surface, winding numbers or raw CT are needed for tracing. Use acquisition `20250521151220` for inspection. The projection parameters are specific to this crop. This is a way to propose surfaces where no reliable axis passes through the volume.

## Run it

From the repository root on Linux, use Python 3.10+ and a C++17 compiler. Use a fresh output directory. Reserve space for the 1.61 GB M7 crop, its source chunks, the ray table and the output grids. The command downloads missing public data and compiles the CPU kernel locally.

```sh
python3 -m pip install -r recto/flow/requirements.txt pillow imagecodecs
python3 -m recto.winding.fan proposals --build --fetch cache --export 80
```

For a smaller review set use `--export 5`. For a rerun use `--crop proposals/m7.npy` in place of `--fetch cache`. Both paths verify the input digest. Inspect `proposals/fan-0001.tifxyz` first. The global XYZ coordinates are stored as float32 and missing positions as −1. The nominal scale of 0.5 corresponds to the two-voxel axial spacing. Physical column spacing changes with radius. Avoid inferring area from image dimensions.

- `report.json` records input, timing through component ranking and totals.
- `components.json` records every retained grid in decreasing corner area, including its XYZ digest, depth range and the location of its first row and column in the sampling grid.
- `rays.npz` holds the sparse projection for re-extracting components without fetching M7 again. See [selected](fan.py).

## Size and continuity

The crop and area convention match the [HoloLock 0.5.1 public report](https://github.com/HassamGani/hololock/blob/d869f6392206efa13490831710f83812fcf1c75e/benchmarks/unwrap_v051.json#L1277-L1330). The table separates the published report from our calculations. Each row describes proposed surface, including possible incorrect joins, duplicate coverage and known material.

| Source | Grids | Total cm² | Largest cm² | ≥0.5 cm² | ≥1 cm² | ≥72% height | ≥99% height |
|---|---:|---:|---:|---:|---:|---:|---:|
| HoloLock, published | 1,600 | 50.119 | 1.090 | 25 | 1 | 45 | — |
| HoloLock, our rerun | 1,600 | 50.158 | 1.085 | 25 | 1 | 44 | 16 |
| HoloLock, rerun exports | 80 | 31.901 | 1.085 | 25 | 1 | 42 | 16 |
| Scroll Layers, by area | 1,600 | 54.255 | 1.465 | 42 | 20 | 60 | 38 |
| Scroll Layers, export | 80 | 49.181 | 1.465 | 42 | 20 | 60 | 38 |

The 80 exports contain 23,090,707 complete cells and 23,401,862 vertices. Summing both triangles per complete quad gives 49.423 cm² on those exports and 54.525 cm² on the first 1,600. The table instead uses the area of the parallelogram at the first corner. The largest grid spans z 12752–14286 and has 640,488 cells. Its XYZ SHA-256 is `93a8cf58f939f7db717a9368add8c21528ac53886aee1b66bf946c58cde61b55`.

The graph and ranking took 35.83 s in one CPU run with the input already on disk. This excludes fetching, hashing, compiling, writing and all CT processing. We make no speed comparison to an end-to-end rendering run.

## How the projection works

1. Place an origin outside each XY slice at local x = 1120. Move y linearly from 1180 to 340 along z. Every second slice, cast 1,545 rays around the negative x direction, one per 1/515 radian. We tried several origins and spacings and used output sizes and continuity to choose this one. A literal estimate of the scroll axis worked poorly for this crop.
2. Sample the M7 field bilinearly at one-voxel radial steps and interpolate threshold crossings at 127.5. Keep the middle of runs 0.7–10 voxels thick, with at least 2.2 voxels of open space to either side and at least four voxels between centers. Wide, merged and badly truncated layers can disappear here.
3. Link angular and axial neighbors only when depth changes by at most 3.5 voxels and less than half the local spacing at each end. Process short links with distinct, well-separated runs first. Refuse each merge that would assign two depths to one ray in the merged component.
4. Remove endpoints of excessive depth changes that appear after union. Remove vertices incident to a cell with an edge longer than six voxels or a normal cosine ≤0.1 between its two triangles. Split into edge-connected sets with at least 48 quads and require each vertex mask to reproduce the exact cells.

Two components present at both ends of a sampling edge cannot swap radial order across that edge. Their separation at both ends would require a change of at least eight voxels in signed distance, while the two steps together can change it by at most seven. **This is a local check.** Components can still follow the wrong physical sheet at contacts or where one disappears. The [external test](fan-plan.md) measures agreement on other people's traces, including failures and ambiguous intersections.
