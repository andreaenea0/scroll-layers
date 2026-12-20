# Correcting a GrowPatch edge with local CT

Starting from the same GrowPatch proposals, [the calibrated refit](https://github.com/andreaenea0/scroll-layers/tree/5777d5414db6634f29e3c8baedc26f5b0dada98d/recto) improved **25 of the 28** PHerc. 139 extension scores in [Mihajlo Nestorović’s public 80-case subset](https://github.com/nestorvfx/RectoLocalScrollSolvers/blob/54435f432b755469c4214105037507f667dd18f9/docs/results/subset80.txt). It held all 190,720 supplied positions fixed across the runs. All 15 long extensions improved over GrowPatch. Three short examples regressed, by at most 2.10 points. [Try one patch and inspect a success, a partial recovery and a regression](fixtures/README.md).

## Results

| Method | Mean | Location | Pooled | Within one voxel | Missed or far |
|:---|---:|---:|---:|---:|---:|
| E | 24.39 | 22.85 | 10.06 | 9.83% | 69.17% |
| G · GrowPatch | 81.82 | 82.93 | 77.99 | 33.93% | 6.80% |
| S5 | 33.73 | 31.80 | 15.53 | 14.64% | 60.10% |
| GF4Cmed | 72.02 | 73.45 | 69.17 | 29.97% | 15.77% |
| GF4Cmedx1T | 76.25 | 78.45 | 77.71 | 32.51% | 13.05% |
| GF4CmedK | 82.70 | 83.95 | 79.81 | 37.66% | 6.99% |
| GF4Cmedx1TK | 81.89 | 83.07 | 80.73 | 35.30% | 7.81% |
| RF | 71.30 | 70.81 | 70.19 | 26.33% | 16.13% |
| RFS | 71.00 | 70.73 | 67.31 | 24.94% | 15.73% |
| **G + calibrated refit** | 85.96 | 86.40 | 79.74 | 41.18% | 5.36% |

The mean gives each case one vote, the location column gives each winding and location pair one vote, and the pooled score gives each target point one vote. The last two columns average fractions by case. “Missed or far” counts missing coverage and errors at least half the winding spacing. Treat it as a warning measure. It cannot alone identify a jump to another winding.

The refit has the highest mean in this table. **When weighting by area, the strongest SurfNet variant is ahead by 0.99 points.** The five largest patches account for 512,000 of the 808,000 targets. In particular, a local shift cannot recover the sheet once the proposal has followed another layer for several millimeters. The lowest refit score is 57.99.

| New width | Cases | GrowPatch | GF4CmedK | GF4Cmedx1TK | Calibrated refit | Improved vs GrowPatch |
|:---|---:|---:|---:|---:|---:|---:|
| 1.9 or 3.8 mm | 13 | 84.60 | 84.46 | 82.25 | 91.36 | 10 |
| 7.6 mm | 10 | 81.07 | 82.75 | 82.54 | 83.25 | 10 |
| 15.2 mm | 5 | 76.08 | 78.04 | 79.64 | 77.33 | 5 |

The 13 short cases informed development. The calibrated code was published before its evaluation on the 15 longer extensions. We had already seen the other methods’ results and our [direct CT results](evidence.md) on those cases. The 28 cases span four windings and 11 locations. Several target regions coincide or overlap. They are useful for comparing two methods on the same input but cannot stand in for 28 independent sites or a new scroll.

## Per case

| Benchmark case | G | GF4CmedK | GF4Cmedx1TK | Refit | Δ vs G | Missed or far, G → refit |
|:---|---:|---:|---:|---:|---:|---:|
| `0139_w056__03_extend_side_k64_s40__L0` | 95.87 | 83.40 | 76.72 | 97.53 | +1.66 | 0.00% → 0.00% |
| `0139_w056__04_extend_side_k40_s40__L0` | 95.85 | 80.85 | 78.05 | 97.42 | +1.57 | 0.00% → 0.00% |
| `0139_w056__04_extend_side_k40_s40__L1` | 79.58 | 83.42 | 84.37 | 85.98 | +6.40 | 9.25% → 0.00% |
| `0139_w056__05_extend_side_k40_s80__L0` | 84.73 | 87.47 | 86.41 | 90.33 | +5.60 | 5.73% → 0.56% |
| `0139_w056__05_extend_side_k64_s160__L0` | 79.59 | 83.64 | 83.03 | 82.31 | +2.72 | 11.22% → 9.38% |
| `0139_w056__05_extend_side_k64_s160__L1` | 84.36 | 84.23 | 84.72 | 85.71 | +1.35 | 5.21% → 3.40% |
| `0139_w056__07_extend_side_k40_s320__L0` | 79.09 | 79.07 | 76.56 | 80.15 | +1.06 | 11.96% → 11.58% |
| `0139_w057__04_extend_side_k40_s40__L2` | 80.01 | 91.21 | 89.91 | 91.23 | +11.22 | 1.62% → 0.44% |
| `0139_w057__04_extend_side_k64_s80__L2` | 78.01 | 80.73 | 83.78 | 86.21 | +8.20 | 3.97% → 3.33% |
| `0139_w057__05_extend_side_k64_s160__L0` | 84.85 | 85.02 | 88.42 | 85.21 | +0.36 | 1.89% → 1.82% |
| `0139_w057__07_extend_side_k40_s320__L0` | 79.70 | 80.35 | 80.04 | 80.12 | +0.42 | 5.94% → 5.58% |
| `0139_w057__07_extend_side_k40_s320__L1` | 90.42 | 93.86 | 96.39 | 93.32 | +2.90 | 2.08% → 1.73% |
| `0139_w058__03_extend_side_k64_s40__L0` | 71.20 | 76.61 | 71.86 | 96.34 | +25.14 | 1.38% → 0.00% |
| `0139_w058__04_extend_side_k40_s40__L0` | 71.02 | 77.84 | 75.65 | 96.14 | +25.12 | 1.56% → 0.00% |
| `0139_w058__04_extend_side_k40_s40__L2` | 97.64 | 92.37 | 84.97 | 97.04 | -0.60 | 0.69% → 0.38% |
| `0139_w058__05_extend_side_k64_s160__L0` | 73.38 | 77.13 | 74.28 | 76.83 | +3.45 | 8.14% → 6.71% |
| `0139_w058__05_extend_side_k64_s160__L1` | 84.33 | 84.94 | 85.03 | 85.68 | +1.35 | 9.08% → 7.82% |
| `0139_w058__05_extend_side_k64_s160__L2` | 90.02 | 91.92 | 85.80 | 91.44 | +1.42 | 2.29% → 2.61% |
| `0139_w058__06_extend_side_k40_s160__L0` | 73.82 | 76.21 | 74.08 | 77.41 | +3.59 | 7.65% → 6.06% |
| `0139_w058__07_extend_side_k40_s320__L0` | 73.37 | 76.50 | 79.25 | 75.05 | +1.68 | 15.23% → 14.22% |
| `0139_w058__07_extend_side_k40_s320__L1` | 57.82 | 60.40 | 65.97 | 57.99 | +0.17 | 33.78% → 32.33% |
| `0139_w059__03_extend_side_k64_s40__L1` | 96.78 | 97.12 | 96.28 | 95.86 | -0.92 | 2.00% → 2.06% |
| `0139_w059__04_extend_side_k40_s40__L0` | 88.06 | 84.62 | 74.78 | 91.18 | +3.12 | 0.81% → 0.38% |
| `0139_w059__04_extend_side_k64_s80__L1` | 96.14 | 94.19 | 93.67 | 94.04 | -2.10 | 0.00% → 0.00% |
| `0139_w059__04_extend_side_k64_s80__L2` | 64.89 | 68.16 | 72.76 | 68.32 | +3.43 | 21.37% → 17.16% |
| `0139_w059__05_extend_side_k64_s160__L2` | 73.43 | 74.77 | 77.10 | 76.11 | +2.68 | 13.45% → 11.00% |
| `0139_w059__06_extend_side_k40_s160__L1` | 94.01 | 94.64 | 94.67 | 95.90 | +1.89 | 0.24% → 0.19% |
| `0139_w059__06_extend_side_k40_s160__L2` | 72.88 | 75.04 | 78.24 | 75.92 | +3.04 | 13.75% → 11.37% |

G is GrowPatch. GF4CmedK refines G with SurfNet and retains G where estimates disagree. GF4Cmedx1TK adds another solve. S5 starts SurfNet without GrowPatch. E is the thin plate, RF and RFS are recto local solvers. [Method definitions](https://github.com/nestorvfx/RectoLocalScrollSolvers/blob/54435f432b755469c4214105037507f667dd18f9/docs/SUPPLEMENTARY.md) · [Published scores](https://github.com/nestorvfx/RectoLocalScrollSolvers/blob/54435f432b755469c4214105037507f667dd18f9/docs/results/scores.jsonl) · [Recto scores](https://github.com/nestorvfx/RectoLocalScrollSolvers/blob/54435f432b755469c4214105037507f667dd18f9/docs/results/scores_recto.jsonl) · [Our measurements and output digests](refit.json)

The tables use the published four-decimal summaries for previously reported methods. We ran GrowPatch again for every input and passed its fine-grid result to the same calibrated correction in all cases. Both surfaces were scored by the [original evaluator](https://github.com/nestorvfx/RectoLocalScrollSolvers/blob/54435f432b755469c4214105037507f667dd18f9/benchmark/score_surface.py) on CPU. The JSON includes our GrowPatch measurements. All 28 GrowPatch scores match the published values to four decimal places. Three of the corresponding `wrong_sheet` fractions differ by 0.0001.

The [metric](README.md#comparison) allows two voxels of normal error before the score begins to decline, with zero at half the winding spacing. A target that misses the proposal laterally by over three voxels scores zero. The surface grid can be completely filled and still miss part of the target. An accepted geometric fit still needs inspection against the scan.

## Reproduce one trial or the full set

[The small demo](fixtures/README.md) includes the approved coordinates and the original proposal. For a full rebuild use the [upstream instructions](https://github.com/nestorvfx/RectoLocalScrollSolvers/blob/54435f432b755469c4214105037507f667dd18f9/docs/GUIDE.md) and their published revision `54435f432b755469c4214105037507f667dd18f9`. Use `benchmark/bench.py cases` with `benchmark/cases.yaml` and `benchmark/cases_ctx64.yaml` in separate work directories. Each record in [refit.json](refit.json) identifies the config and name. The four input meshes are the benchmark's official t2 registrations. We used local copies and set `spacing_vox` to the exact reported spacing for the corresponding winding instead of estimating it again from the neighboring winding.

Use [VC3D e5707e4](https://github.com/ScrollPrize/villa/releases/download/vc3d-archive-latest-454931750/VC3D-e5707e4-2026-11-23-linux-x86_64.AppImage) with SHA-256 `70bf59efe05366916a414dd372687ae0ca6a503c9ca0d5978c9f2f011f645e6b`. The PHerc. 139 prediction root in the public bucket is `PHerc0139/representations/predictions/surfaces/20250728140407-surface-20260413222639-surface-m7-L0-th0.2`. Use the complete `.zarr` pyramid and matching `.normal-grids`. For compatibility with this build, present the Zarr levels 0 through 5, `.zattrs` and `.zgroup` in a separate directory without the extra provenance file `metadata.json`. Keep the normal grids’ own metadata. Use a local filesystem supporting atomic renames for GrowPatch.

In the upstream Python environment, set `CASE` to the generated case directory, `M7` to the local path prefix without either suffix and `APP` to the extracted VC3D `AppRun`. Use a fresh working directory at the benchmark checkout with `PYTHONPATH` including the checkout and its `benchmark` subdirectory.

```python
import os
from pathlib import Path
from bench import user_inputs
from surfnet.infer.grow import grow_sheet

case = Path(os.environ["CASE"])
m7 = os.environ["M7"]
user_inputs(case, {"pitch_um": 9.362}, Path("inputs"))
grow_sheet("inputs/sheet", "inputs/known.png", "inputs/area.png",
           m7 + ".zarr", m7 + ".normal-grids", 9.362, os.environ["APP"],
           "grown", threads=1, timeout=760)
```

Set `LAYERS` to the absolute path of this checkout. `N` is the number following `_s` in the case name. Use the same input files for the comparison.

```sh
node "$LAYERS/recto/refit.cjs" 139 inputs/sheet grown/surface right "$N" \
  after --fetch ct-cache --calibrate
python benchmark/score_surface.py --case "$CASE" --device cpu \
  grown/surface after/refined.tifxyz
```

The upstream CLI rounds to one decimal in the terminal. The measurements retain the four decimals returned by `surfnet.eval.score.summary` on a 0–1 scale. We checked the known points against their input float32 values and the valid mask against the union of known and target cells before scoring. Hashes cover all interleaved XYZ values in row order as little-endian float32 with empty cells set to (−1, −1, −1). The benchmark’s [training and dataset notes](https://github.com/nestorvfx/RectoLocalScrollSolvers/blob/54435f432b755469c4214105037507f667dd18f9/README.md) and our [data credits](../DATA_SOURCES.md) apply.
