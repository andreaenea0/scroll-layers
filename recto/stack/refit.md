# Refine an existing TIFXYZ with native CT

[Measurements by crop and full mesh](refit.json) · [Code](refit.py) · [Benchmark](refit_test.py) · [Image generator](refit_views.py) · [Data credits](../../DATA_SOURCES.md)

Start with one existing segment and its 8-bit CT. The command writes a second segment you can inspect alongside it in VC3D. No M7 download, alignment to flanking meshes, model weights or GPU are required for refinement.

On 19 crops of Jay Carter's public Interleaf meshes, the original grid placed **11,410 of 16,060** test intersections within two voxels of an ATLAS-15k reference. With the same grid spacing and the same CT, HoloLock 0.5.1 placed **10,022** at its default settings and **11,000** with [more local smoothing](#a-shorter-smoothing-distance-in-hololock). Scroll Layers placed **13,746**. At four voxels the unmodified grid leads by 44. These are geometric measurements on selected regions. A contact can look locally convincing and still lead to the wrong sheet.

## Try it on your mesh

Run from the repository root with Python 3.10+ and a fresh output directory.

```sh
python3 -m pip install -r recto/flow/requirements.txt imagecodecs pillow
python3 -m recto.stack.refit source.tifxyz review --npy ct.npy --origin 3840 2304 3072
```

- Supply a uint8 array in **Z, Y, X** order. Replace the three numbers with the native **X, Y, Z** of its first voxel. The surface must use the same coordinates. Include at least 13 voxels of halo. Keep the two positive `scale` entries in `meta.json`. Set `--volume-id ID` if it omits the volume. A zero in `mask.tif` excludes that vertex.
- For a segment on the public T2 volume of PHerc. 139 or PHerc. 1447, replace `--npy ct.npy --origin 3840 2304 3072` with `--scroll 139 --fetch cache` or `--scroll 1447 --fetch cache`. A full segment can fetch many GB.
- Load `review/refit.tifxyz` as a separate segment. Compare the output against the original on adjacent sections, especially where fibers touch or the surface normal changes abruptly. A column tangent crossed with a row tangent defines the positive direction. Use `--flip` for the other orientation. The tested Interleaf grids use the default.
- `review/result.json` records displacement percentiles, valid counts and coordinate digests. The grid retains its dimensions unless you set `--double`, which subdivides complete cells, doubles each scale value and samples the CT again. The exporter writes geometry. Original annotations and derived layers stay with the input.

### Recreate one input from public data

Download [Interleaf-Meshes.zip](https://interleaf-papyrus.yjd9g65nvj.chatgpt.site/Interleaf-Meshes.zip) separately. The [archive loader](exports.py) checks SHA-256 `a8d1f1a81878db36582fc1eaab088efe1e12d6829a10d6a552f388884c4ca455`. The first command prepares a single 384³ crop and a starting TIFXYZ. The next two run the same refinement with local and streamed CT respectively.

```sh
python3 -m recto.stack.refit_test Interleaf-Meshes.zip example --example --fetch cache
python3 -m recto.stack.refit example/start.tifxyz local --npy example/ct.npy --origin 3840 2304 3072
python3 -m recto.stack.refit example/start.tifxyz streamed --scroll 139 --fetch cache
```

Both runs sampled 1,491 vertices and returned 1,490 vertices and 1,400 complete quads. Their little-endian float32 XYZ arrays gave the same SHA-256 `a4553ff287e475a3529e29f376a660fd9f96552692e35bd80826267ec5d28c64`. Look near **X 4066, Y 2461, Z 3261** in volume **20250728140407**.

## How the correction works

We smooth tangents on the valid grid and sample 23 trilinear intensities from −11 to +11 along each normal. A Gaussian smooths in depth (σ 0.95 voxels) and across the grid (σ 0.68 original spacings), with mask normalization at holes. The [previously released score](ridge.py) rewards a bright face and a darker band behind it. At each half-voxel shift from −6 to +6 it uses

```text
0.65 I(s + 0.60) + 0.35 I(s + 1.30) − 0.65 I(s − 4.25) − 2 s².
```

A quadratic interpolation around the maximum gives the displacement. Incomplete profiles stay fixed before pruning. The [cell checks](../winding/solver.py) can remove vertices, including isolated islands and corners of folded or strongly distorted cells. This narrow search is meant for a sheet already close to the desired face. It can sharpen the wrong face or lose the original trace. It cannot resolve which way to continue through a large break.

## Matched crops

We used [the four released Interleaf grids](exports.md) as input to both methods. We passed the same cropped TIFXYZ, scale metadata, CT and origin to the default [HoloLock 0.5.1 refinement](https://github.com/HassamGani/hololock/blob/d869f6392206efa13490831710f83812fcf1c75e/src/hololock/refine.py) and to Scroll Layers. For Scroll Layers the scale travels with the output and does not enter the displacement calculation. The grid scales are 0.09756148 on PHerc. 139 and 0.1 on PHerc. 1447. HoloLock supports multiple surfaces, Voronoi limits and depth stacks. We test its single-segment geometry here, with no neighbors supplied to either method. This leaves its multi-sheet capabilities untested.

| Output | Available | ≤1 voxel | ≤2 voxels | ≤4 voxels |
|---|---:|---:|---:|---:|
| Unchanged Interleaf | 16,060 | 6,473 | 11,410 | **15,580** |
| HoloLock | 16,050 | 5,462 | 10,022 | 15,052 |
| Scroll Layers | 16,054 | 10,079 | **13,746** | 15,536 |
| Scroll Layers, double density per axis | 16,057 | 10,337 | 13,901 | 15,483 |

All columns count hits among 16,060 originally covered rays. Missing intersections count as failures. Two-voxel accuracy at the original density was 71.05%, 62.40% and 85.59% respectively.

| Gap | Crops | Rays | Input ≤2 | HoloLock ≤2 | Scroll Layers ≤2 |
|---|---:|---:|---:|---:|---:|
| PHerc. 139 · 46–47 | 6 | 3,036 | 2,237 | 2,056 | 2,741 |
| PHerc. 139 · 49–51 | 1 | 4 | 4 | 2 | 3 |
| PHerc. 1447 · 58–60 | 6 | 6,858 | 5,075 | 4,259 | 6,133 |
| PHerc. 1447 · 60–62 | 6 | 6,162 | 4,094 | 3,705 | 4,869 |

At two voxels Scroll Layers improves on each comparator in 18 of 19 crops. The two exceptions differ. On the two-ray crop HoloLock gets both and Scroll Layers gets one. On the four-ray crop the unchanged input gets all four and Scroll Layers gets three. All other crops contain at least 338 rays. Neither refiner triggered our orientation and distortion check against the original grid in these 19 crops.

### A shorter smoothing distance in HoloLock

HoloLock's [default face displacement smoothing](https://github.com/HassamGani/hololock/blob/d869f6392206efa13490831710f83812fcf1c75e/src/hololock/refine.py#L250-L251) has σ = 12 **grid cells**, or roughly 120–123 native voxels at these spacings. That is a wide neighborhood for a 384-voxel crop. We therefore tried one alternative after the main test. We used σ = 0.68 grid cells across every crop, matching the nominal spatial scale of the profile smoothing above. HoloLock applies it to shifts, whereas Scroll Layers applies it to intensities before selecting the shift. Other settings stayed fixed. The CT digests, case counts, origins and results of all three non-HoloLock methods were identical on replay.

| Output | Available | ≤1 voxel | ≤2 voxels | ≤4 voxels |
|---|---:|---:|---:|---:|
| HoloLock, σ = 12 | 16,050 | 5,462 | 10,022 | 15,052 |
| HoloLock, σ = 0.68 | 16,050 | 4,678 | 11,000 | 15,355 |
| Scroll Layers, original spacing | 16,054 | 10,079 | 13,746 | 15,536 |

The shorter setting gains 978 hits at two voxels and loses 784 at one. At two voxels Scroll Layers reaches **85.59%** versus **68.49%**, winning 16 and losing three of 19. The losses include a two-ray crop and the same PHerc. 1447 region in two separate gap tests at XYZ origin (3072, 2688, 11520). HoloLock reaches 1,758 versus 1,712 of 2,038 and 1,422 versus 1,362 of 1,672 there. Cases can be spatially dependent. At four voxels the unmodified input still leads overall. We did not optimize either method per crop. [Counts for all 19 comparisons](refit-sigma.json), matched to [the original cases](refit.json) by gap and index.

**Selection matters.** We started with the four 384³ boxes per gap from Interleaf. We added up to five nonoverlapping same-sized boxes per gap by descending count of eligible [ATLAS rays](exports.md#intersection-accuracy) covered by the original grid in aligned spatial bins. We kept vertices at least 16 voxels inside the crop, limited targets to the inner 320³ and required a crossing on the cropped input. Thirteen of 32 boxes had zero test rays and remain in the JSON. These 19 boxes include three from the original selection. Neither refinement saw ATLAS. The selection uses reference availability, the methods can share upstream data, and these gaps include development regions. Nearby counts are correlated. Treat this as a reproducible exploratory comparison.

## Whole input grids

We also refit all four original segments using the public CT block reader. We score every eligible reference ray intersecting the original grid, before cropping. The [earlier paired comparison](exports.md) instead required coverage by an independently generated second mesh. HoloLock is only measured on the matched crops above.

| Gap | Input rays | Input ≤2 | Refit ≤2 | Double ≤2 | Input ≤4 | Refit ≤4 |
|---|---:|---:|---:|---:|---:|---:|
| PHerc. 139 · 46–47 | 19,935 | 13,354 | 17,101 | 17,328 | 18,417 | 18,601 |
| PHerc. 139 · 49–51 | 29 | 29 | 28 | 29 | 29 | 29 |
| PHerc. 1447 · 58–60 | 16,735 | 12,506 | 14,763 | 14,947 | 16,117 | 16,174 |
| PHerc. 1447 · 60–62 | 14,034 | 9,296 | 11,136 | 11,292 | 13,183 | 13,134 |
| All four | 50,733 | 35,185 | 43,028 | 43,596 | 47,746 | 47,938 |

## Same-scale views

These are all three boxes from the original set with at least one test ray. The top row samples the CT over 32 × 24 cells at 12 pixels per grid interval, centered on the source vertex nearest the box center. The bottom row uses the same native XY plane and the measured surface intersections. The intensity window is 36–178 throughout. Missing cells in the surface view are black. Brightness can also change when the grid moves between faces.

### PHerc. 139 · 46–47 · box 0

X 4066, Y 2461, Z 3261. Box indices start at zero.

| Original Interleaf · amber | HoloLock · blue | Scroll Layers · mint |
|---|---|---|
| ![Original Interleaf CT surface at Z 3261](../../evidence/refit-46-input-surface.png) | ![HoloLock CT surface at Z 3261](../../evidence/refit-46-hololock-surface.png) | ![Scroll Layers CT surface at Z 3261](../../evidence/refit-46-refit-surface.png) |
| ![Original Interleaf XY slice at Z 3261](../../evidence/refit-46-input-xy.png) | ![HoloLock XY slice at Z 3261](../../evidence/refit-46-hololock-xy.png) | ![Scroll Layers XY slice at Z 3261](../../evidence/refit-46-refit-xy.png) |

### PHerc. 1447 · 58–60 · box 2

X 3648, Y 2608, Z 13289. Box indices start at zero.

| Original Interleaf · amber | HoloLock · blue | Scroll Layers · mint |
|---|---|---|
| ![Original Interleaf CT surface at Z 13289](../../evidence/refit-58-input-surface.png) | ![HoloLock CT surface at Z 13289](../../evidence/refit-58-hololock-surface.png) | ![Scroll Layers CT surface at Z 13289](../../evidence/refit-58-refit-surface.png) |
| ![Original Interleaf XY slice at Z 13289](../../evidence/refit-58-input-xy.png) | ![HoloLock XY slice at Z 13289](../../evidence/refit-58-hololock-xy.png) | ![Scroll Layers XY slice at Z 13289](../../evidence/refit-58-refit-xy.png) |

### PHerc. 1447 · 60–62 · box 0

X 4024, Y 2610, Z 13249. Box indices start at zero.

| Original Interleaf · amber | HoloLock · blue | Scroll Layers · mint |
|---|---|---|
| ![Original Interleaf CT surface at Z 13249](../../evidence/refit-60-input-surface.png) | ![HoloLock CT surface at Z 13249](../../evidence/refit-60-hololock-surface.png) | ![Scroll Layers CT surface at Z 13249](../../evidence/refit-60-refit-surface.png) |
| ![Original Interleaf XY slice at Z 13249](../../evidence/refit-60-input-xy.png) | ![HoloLock XY slice at Z 13249](../../evidence/refit-60-hololock-xy.png) | ![Scroll Layers XY slice at Z 13249](../../evidence/refit-60-refit-xy.png) |

## Reproduce the comparison

Use Linux with a C++20 compiler and Python 3.11+ in a fresh environment. The CT and [ATLAS cache](atlas.md) may use many GB. HoloLock and ATLAS are unnecessary for ordinary refinement. HoloLock is needed for the comparison figures.

```sh
python3 -m pip install -r recto/flow/requirements.txt pyarrow requests imagecodecs pillow
python3 -m pip install git+https://github.com/HassamGani/hololock.git@d869f6392206efa13490831710f83812fcf1c75e
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
c++ -O3 -std=c++17 -fPIC -shared recto/stack/atlas.cpp -o recto/stack/atlas.so
c++ -O3 -std=c++17 -fPIC -shared recto/winding/crossing.cpp -o recto/winding/crossing.so
python3 -m recto.stack.refit_test Interleaf-Meshes.zip comparison --fetch cache --atlas atlas
python3 -m recto.stack.refit_views Interleaf-Meshes.zip plots --fetch cache
python3 -m recto.stack.refit_test Interleaf-Meshes.zip shorter --fetch cache --atlas atlas --cached --crops-only --snap-sigma 0.68
```

[refit.json](refit.json) combines the four per-gap files in `comparison` under `intervals` and `plots/views.json` under `views`. The two entries in `flags` count flagged cells in HoloLock and the original-density refit, in that order. The images use the Vesuvius Challenge acquisitions and the Interleaf proposals credited in [Data sources](../../DATA_SOURCES.md).
