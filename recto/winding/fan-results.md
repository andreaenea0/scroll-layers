# Which PHerc. 1447 surfaces can one exported grid cover?

[Protocol as published before scoring](https://github.com/andreaenea0/scroll-layers/blob/015805820da3aaa41a2c616919549e3238f49445/recto/winding/fan-plan.md) · [Measurements and hashes](fan-results.json) · [CT comparisons](fan-panels.md) · [Run the tracer](fan.md)

With 80 outputs per method, Scroll Layers reaches an average of **52.49%** of the eligible points per ATLAS patch within two voxels using one grid per patch. Our rerun of [HoloLock 0.5.1](https://github.com/HassamGani/hololock/tree/d869f6392206efa13490831710f83812fcf1c75e) reaches **37.24%**. Scroll Layers wins **14 of 16** patches and loses 389 and 391. This meets the decision rule set before scoring. The difference shrinks when we export every grid or limit our total area.

The crop is the public HoloLock PHerc. 1447 benchmark region. The [moving projection](fan.md#how-the-projection-works) uses only M7. HoloLock uses M7 and CT. Both start without a reference mesh. At evaluation time we intersect every exported grid with the same reference normals. The best grid is chosen with knowledge of the reference. This measures attainable coverage. It does not solve automatic grid selection or establish whether a new sheet is readable.

### CT at ATLAS 392

Left to right, the public reference, Scroll Layers and HoloLock. Black includes gaps and masked regions. These are native CT samples at triangle intersections. [More examples, including both losses](fan-panels.md)

![Native surface comparison at 392](../../evidence/fan-392-surface.png)

| Reference XY | Scroll Layers XY | HoloLock XY |
|---|---|---|
| ![Reference](../../evidence/fan-392-xy0.png) | ![Moving fan](../../evidence/fan-392-xy1.png) | ![HoloLock](../../evidence/fan-392-xy2.png) |

### CT at ATLAS 391, a loss

At this location the missing band through our surface is much wider. HoloLock covers **73.40%** of the eligible points with one grid, against **60.24%** for ours.

![Native surface comparison at 391](../../evidence/fan-391-surface.png)

| Reference XY | Scroll Layers XY | HoloLock XY |
|---|---|---|
| ![Reference](../../evidence/fan-391-xy0.png) | ![Moving fan](../../evidence/fan-391-xy1.png) | ![HoloLock](../../evidence/fan-391-xy2.png) |

## What is counted

ATLAS contributes 668,363 positions across 16 patches. Their centers lie toward the high-z end of the crop, near z = 14016–14203 in the 12752–14287 interval. They overlap and do not test the whole volume uniformly. Three registered windings contribute 17,063 more positions over a broader axial range. These are public, familiar data. There is no independent manual adjudication of disagreements.

The percentages below give every reference equal weight. **One** takes the best single export for each reference at the specified tolerance. **Any** accepts any of the exports. **Multiple** counts sites with more than 0.05 voxel spread between intersections within four voxels. Hits require absolute incidence cosine ≥0.60 and missing hits score zero. Both CT rows apply [the same separate refit](../stack/refit.md) to the original 80 exports.

### ATLAS-15k

| Geometry | One ≤2 | One ≤4 | Any ≤1 | Any ≤2 | Any ≤4 | Any ≤8 | Multiple |
|---|---:|---:|---:|---:|---:|---:|---:|
| Scroll Layers | 52.49 | 64.66 | 35.66 | 58.49 | 72.94 | 80.37 | 0.02 |
| HoloLock | 37.24 | 43.99 | 26.12 | 38.57 | 45.86 | 50.73 | 0.01 |
| Scroll Layers + CT | 54.30 | 57.15 | 49.42 | 60.35 | 64.19 | 69.14 | 0.05 |
| HoloLock + CT | 39.49 | 42.21 | 33.55 | 40.91 | 44.05 | 48.83 | 0.04 |

Pooling positions gives **363,215 vs 252,619** hits within two voxels for the single-grid test. After CT refit this becomes 377,377 vs 268,462, with 12 wins and 4 losses by patch. The refit improves the mean at one and two voxels. It reduces coverage at four and eight. The refit can remove cells where a local correction would distort the grid.

### Registered w058, w060 and w062

| Geometry | One ≤2 | One ≤4 | Any ≤1 | Any ≤2 | Any ≤4 | Any ≤8 | Multiple |
|---|---:|---:|---:|---:|---:|---:|---:|
| Scroll Layers | 31.24 | 44.29 | 17.62 | 33.27 | 48.78 | 61.84 | 0.04 |
| HoloLock | 28.02 | 38.69 | 15.09 | 29.78 | 42.68 | 54.15 | 0.02 |
| Scroll Layers + CT | 24.71 | 38.44 | 14.19 | 26.32 | 42.28 | 54.93 | 0.09 |
| HoloLock + CT | 23.58 | 36.81 | 13.54 | 25.24 | 40.69 | 52.57 | 0.11 |

The single-grid test gives **5,350 vs 4,800** pooled hits before refit, then **4,225 vs 4,031**. Scroll Layers is ahead on all three registered meshes in both comparisons. Refit reduces the single-grid score for both tracers here. We would start with the raw proposals for this region.

### Every reference

Single-grid hits at two voxels, in percent. The ATLAS patch IDs link to each raw surface comparison in reference, Scroll Layers, HoloLock order.

| Target | Eligible | Scroll Layers | HoloLock | Scroll Layers + CT | HoloLock + CT |
|---|---:|---:|---:|---:|---:|
| w058 | 5,922 | 35.02 | 30.95 | 26.36 | 24.77 |
| w060 | 5,694 | 32.09 | 30.05 | 24.85 | 24.31 |
| w062 | 5,447 | 26.60 | 23.06 | 22.93 | 21.66 |
| [386](../../evidence/fan-386-surface.png) | 38,476 | 57.64 | 53.19 | 50.18 | 52.02 |
| [389](../../evidence/fan-389-surface.png) | 33,409 | 42.94 | 47.27 | 45.30 | 51.76 |
| [391](../../evidence/fan-391-surface.png) | 38,060 | 60.24 | 73.40 | 54.35 | 71.99 |
| [392](../../evidence/fan-392-surface.png) | 39,411 | 89.81 | 78.75 | 87.42 | 79.21 |
| [393](../../evidence/fan-393-surface.png) | 50,774 | 57.71 | 52.47 | 57.99 | 56.22 |
| [395](../../evidence/fan-395-surface.png) | 56,892 | 63.62 | 1.91 | 63.57 | 1.95 |
| [397](../../evidence/fan-397-surface.png) | 34,460 | 24.27 | 20.11 | 18.96 | 20.06 |
| [398](../../evidence/fan-398-surface.png) | 36,652 | 47.79 | 0.00 | 50.86 | 0.16 |
| [411](../../evidence/fan-411-surface.png) | 50,112 | 82.00 | 78.73 | 80.67 | 80.33 |
| [415](../../evidence/fan-415-surface.png) | 49,014 | 28.43 | 18.12 | 26.51 | 18.81 |
| [436](../../evidence/fan-436-surface.png) | 20,700 | 18.85 | 0.11 | 22.86 | 0.29 |
| [442](../../evidence/fan-442-surface.png) | 51,584 | 51.75 | 14.70 | 62.77 | 17.90 |
| [443](../../evidence/fan-443-surface.png) | 37,068 | 42.16 | 29.68 | 40.46 | 33.18 |
| [510](../../evidence/fan-510-surface.png) | 47,616 | 52.45 | 37.75 | 76.21 | 45.19 |
| [526](../../evidence/fan-526-surface.png) | 40,935 | 50.18 | 39.34 | 56.56 | 47.37 |
| [532](../../evidence/fan-532-surface.png) | 43,200 | 69.97 | 50.28 | 74.17 | 55.40 |

## How much does the export rule matter?

We added two sensitivity tests **after** seeing the primary result. In the first we take the longest prefix of our original ranking with no more total triangle area than HoloLock’s 80 exports. In the second we evaluate all 1,600 grids per method, including HoloLock grids outside its original 80. The area uses two triangles per cell. The scores are mean single-grid hits within two voxels on ATLAS.

| Selection | Grids, ours / HoloLock | cm², ours / HoloLock | Ours | HoloLock | Wins / losses |
|---|---:|---:|---:|---:|---:|
| Original | 80 / 80 | 49.42 / 31.90 | 52.49% | 37.24% | 14 / 2 |
| Limit our total area | 29 / 80 | 31.25 / 31.90 | 43.70% | 37.24% | 13 / 3 |
| Include smaller grids | 1,600 / 1,600 | 54.52 / 50.15 | 52.49% | 46.07% | 13 / 3 |

The advantage in the primary metric persists at about 6.4 percentage points under either change. The primary export advantage is partly about how much useful surface fits into 80 grids. The original Scroll Layers exports contain 23.40 million vertices compared with 4.93 million for HoloLock. A common area ceiling does not equalize vertex density or compute. **HoloLock wins the one-voxel union test with all 1,600 grids**, 39.58% vs 37.17%. The three registered single-grid scores do not change under either selection test. See the [complete tables](fan-results.json) for pooled counts and different tolerances.

## Reproduce the control

1. Follow [the original build and export](fan.md#run-it), then the [scoring instructions](fan-plan.md#run-the-test), including the command that writes `ct.npy`. This yields `proposals/m7.npy`, `fan-raw.json` and `fan-ct.json`. Use the same CT, the same native voxel frame and fresh output names throughout.
2. Install [HoloLock at d869f63](https://github.com/HassamGani/hololock/tree/d869f6392206efa13490831710f83812fcf1c75e) and its CPU dependencies so that `import hololock` works. Run [fan_control.py](fan_control.py) as below. The replay needs substantially more memory and time than the M7-only projection. Use `--inputs-only` with a different output path to check the axis first, or `--direct` if enough memory is available for its full first stage.
3. Score the actual TIFXYZ files and draw the views. The [image code](fan_views.py) checks each plotted export against the corresponding score file by its geometry digest.

```sh
python3 -m recto.winding.fan_control control --m7 proposals/m7.npy --ct ct.npy --fetch cache
python3 -m recto.winding.fan_test control/whole/tifxyz holo-raw.json --fetch cache --atlas atlas
python3 -m recto.winding.fan_test control/whole/tifxyz holo-ct.json --fetch cache --atlas atlas --refit ct.npy
python3 -m recto.winding.fan_views plots --ct ct.npy --fetch cache --atlas atlas --fan proposals fan-raw.json fan-ct.json --holo control/whole/tifxyz holo-raw.json holo-ct.json
```

For the additional tests run [fan_budget.py](fan_budget.py). Omit `--all` and the second HoloLock run for just the area ceiling. Requesting every output through the stock pipeline can make its final rendering expensive.

```sh
python3 -m recto.winding.fan_control extended-control --m7 proposals/m7.npy --ct ct.npy --fetch cache --export 1600
python3 -m recto.winding.fan_budget sensitivity --fetch cache --atlas atlas --fan proposals --holo control/whole/tifxyz --all extended-control/whole/tifxyz
```

### Rerun details

We used the [original methods and settings](fan-plan.md#region-and-controls) with a recomputed gradient axis. The first stage uses a memory-saving wrapper around the upstream feature functions, tested on a real subvolume as described in the protocol. Our run checkpointed the 16 tile outputs, then the stitched samples and each parameterized surface. We called the upstream intrinsic flattening and export routines and skipped final rendering and bleed verification. The commands above let the upstream driver run those additional steps. The extra 1,600-grid test used the same saved grids. The float32 axis SHA-256 is `685fe5f79803fa2280b1b08b403b1a7f19963f4247ddc4fdb5df5e61ae88e492`. Differences in axis estimation, dependencies and numerical backends can change the results.

On all 1,600 grids our HoloLock replay gives 50.158 cm² by the corner convention, 1.085 cm² largest and 44 grids spanning at least 72% of the crop height. The author's [published figures](https://github.com/HassamGani/hololock/blob/d869f6392206efa13490831710f83812fcf1c75e/benchmarks/unwrap_v051.json#L1277-L1330) are 50.119 cm², 1.090 cm² and 45 respectively. Both runs yield one grid reaching 1 cm². Scroll Layers yields twenty. [Area and limitations](fan.md#size-and-continuity) · [Data attribution](../../DATA_SOURCES.md)
