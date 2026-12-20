# Evidence for growing a single edge

## All 28 one-sided extensions on PHerc. 139

This tests the **standalone CT command** at [9f6e65d](https://github.com/andreaenea0/scroll-layers/tree/9f6e65dbe562ef2cbec66669e7931297ed943180/recto). It includes all cases with `kind=extend` in the [authors' 80-case subset](https://github.com/nestorvfx/RectoLocalScrollSolvers/blob/54435f432b755469c4214105037507f667dd18f9/docs/results/subset80.txt). These total 808,000 target positions with overlaps at 11 locations on four windings. The mean gives each case one vote. The per-location mean first averages within each winding and location ID. Pooling positions gives much more weight to the largest patches.

| Method | Mean score | Per location | Pooled | Missed or at least half a winding away¹ |
|:---|---:|---:|---:|---:|
| E | 24.39 | 22.85 | 10.06 | 69.17% |
| S5 | 33.73 | 31.80 | 15.53 | 60.10% |
| G | 81.82 | 82.93 | 77.99 | 6.80% |
| GF4Cmed | 72.02 | 73.45 | 69.17 | 15.77% |
| GF4Cmedx1T | 76.25 | 78.45 | 77.71 | 13.05% |
| GF4CmedK | 82.70 | 83.95 | 79.81 | 6.99% |
| GF4Cmedx1TK | 81.89 | 83.07 | 80.73 | 7.81% |
| RF | 71.30 | 70.81 | 70.19 | 16.13% |
| RFS | 71.00 | 70.73 | 67.31 | 15.73% |
| corrected | 68.63 | 70.08 | 63.12 | 18.40% |
| draft | 67.29 | 68.88 | 60.59 | 19.49% |

¹ Mean of the case-level `wrong_sheet` fractions. This includes missing coverage. The per-location and pooled columns use the 0–100 score. All aggregates use the upstream four-decimal summaries.

**Where to use it.** If the learned surface volume and normal grids are available on PHerc. 139, start with GrowPatch. Direct CT can be useful on other scans, on a local edge where GrowPatch went wrong or when no prediction volume is available. The [PHerc. 211 example](README.md) belongs to a different dataset. The [draft refit](README.md#refit-a-provisional-extension) is a separate operation and does not change the scores below.

### Breakdown

| Public case | E | G | GF4CmedK | RF | RFS | Draft | Corrected |
|:---|---:|---:|---:|---:|---:|---:|---:|
| `0139_w056__03_extend_side_k64_s40__L0` | 51.66 | 95.87 | 83.40 | 66.50 | 84.38 | 91.09 | 87.21 |
| `0139_w056__04_extend_side_k40_s40__L0` | 51.66 | 95.85 | 80.85 | 82.11 | 85.95 | 91.09 | 87.21 |
| `0139_w056__04_extend_side_k40_s40__L1` | 48.15 | 79.58 | 83.42 | 52.23 | 56.36 | 96.51 | 94.57 |
| `0139_w056__05_extend_side_k40_s80__L0` | 34.74 | 84.73 | 87.47 | 78.30 | 83.53 | 85.69 | 82.67 |
| `0139_w056__05_extend_side_k64_s160__L0` | 20.82 | 79.59 | 83.64 | 74.47 | 76.86 | 72.93 | 75.58 |
| `0139_w056__05_extend_side_k64_s160__L1` | 14.54 | 84.36 | 84.23 | 51.70 | 52.43 | 77.21 | 80.04 |
| `0139_w056__07_extend_side_k40_s320__L0` | 5.60 | 79.09 | 79.07 | 69.24 | 70.08 | 62.71 | 66.58 |
| `0139_w057__04_extend_side_k40_s40__L2` | 42.31 | 80.01 | 91.21 | 65.88 | 68.16 | 71.58 | 69.90 |
| `0139_w057__04_extend_side_k64_s80__L2` | 19.53 | 78.01 | 80.73 | 77.64 | 77.06 | 70.98 | 73.09 |
| `0139_w057__05_extend_side_k64_s160__L0` | 12.39 | 84.85 | 85.02 | 92.42 | 85.76 | 65.98 | 66.55 |
| `0139_w057__07_extend_side_k40_s320__L0` | 5.91 | 79.70 | 80.35 | 76.70 | 73.26 | 61.29 | 63.38 |
| `0139_w057__07_extend_side_k40_s320__L1` | 7.08 | 90.42 | 93.86 | 78.43 | 75.54 | 65.55 | 68.56 |
| `0139_w058__03_extend_side_k64_s40__L0` | 42.43 | 71.20 | 76.61 | 74.63 | 77.10 | 65.08 | 74.07 |
| `0139_w058__04_extend_side_k40_s40__L0` | 42.43 | 71.02 | 77.84 | 78.69 | 80.08 | 65.08 | 74.07 |
| `0139_w058__04_extend_side_k40_s40__L2` | 73.87 | 97.64 | 92.37 | 71.89 | 68.05 | 70.70 | 77.15 |
| `0139_w058__05_extend_side_k64_s160__L0` | 18.51 | 73.38 | 77.13 | 75.83 | 64.24 | 46.75 | 49.74 |
| `0139_w058__05_extend_side_k64_s160__L1` | 11.34 | 84.33 | 84.94 | 82.09 | 82.96 | 74.09 | 76.61 |
| `0139_w058__05_extend_side_k64_s160__L2` | 15.45 | 90.02 | 91.92 | 60.24 | 57.57 | 46.47 | 48.16 |
| `0139_w058__06_extend_side_k40_s160__L0` | 18.51 | 73.82 | 76.21 | 75.47 | 61.58 | 46.75 | 49.74 |
| `0139_w058__07_extend_side_k40_s320__L0` | 7.91 | 73.37 | 76.50 | 78.25 | 68.14 | 57.54 | 58.85 |
| `0139_w058__07_extend_side_k40_s320__L1` | 5.68 | 57.82 | 60.40 | 39.18 | 40.70 | 49.04 | 53.48 |
| `0139_w059__03_extend_side_k64_s40__L1` | 26.16 | 96.78 | 97.12 | 36.27 | 42.19 | 47.19 | 33.79 |
| `0139_w059__04_extend_side_k40_s40__L0` | 25.05 | 88.06 | 84.62 | 74.86 | 82.31 | 94.84 | 92.40 |
| `0139_w059__04_extend_side_k64_s80__L1` | 26.56 | 96.14 | 94.19 | 89.12 | 86.39 | 69.40 | 73.37 |
| `0139_w059__04_extend_side_k64_s80__L2` | 30.43 | 64.89 | 68.16 | 76.33 | 75.90 | 54.36 | 57.24 |
| `0139_w059__05_extend_side_k64_s160__L2` | 6.73 | 73.43 | 74.77 | 62.29 | 61.20 | 58.47 | 58.95 |
| `0139_w059__06_extend_side_k40_s160__L1` | 10.82 | 94.01 | 94.64 | 93.40 | 88.49 | 67.31 | 69.66 |
| `0139_w059__06_extend_side_k40_s160__L2` | 6.73 | 72.88 | 75.04 | 62.32 | 61.65 | 58.47 | 58.95 |
| **Mean** | 24.39 | 81.82 | 82.70 | 71.30 | 71.00 | 67.29 | 68.63 |

The first five columns are reported scores from [GrowPatch and SurfNet](https://github.com/nestorvfx/RectoLocalScrollSolvers/blob/54435f432b755469c4214105037507f667dd18f9/docs/results/scores.jsonl) and the [recto solver](https://github.com/nestorvfx/RectoLocalScrollSolvers/blob/54435f432b755469c4214105037507f667dd18f9/docs/results/scores_recto.jsonl). E is thin plate. G is GrowPatch, the official tracer. GF4CmedK adds a SurfNet correction with a fallback to G. RF and RFS use the authors’ recto method. See [their protocol](https://github.com/nestorvfx/RectoLocalScrollSolvers/blob/54435f432b755469c4214105037507f667dd18f9/docs/SUPPLEMENTARY.md) for all settings. No method is selected on a per-case basis.

We used the [released command](https://github.com/andreaenea0/scroll-layers/tree/9f6e65dbe562ef2cbec66669e7931297ed943180/recto) for the last two columns. For each case we generated the known-only input using the benchmark's `user_inputs`. Run `node recto/extend.cjs 139 PATH_TO_SHEET right N FRESH_OUT --fetch CACHE` with N equal to the number after `_s` in the name. The coordinate images are measured only on the left band. After prediction we checked that the measured coordinates were unchanged and the output covered exactly the union of the known and target masks. We evaluated both outputs with the original `surfnet.eval.score_gpu.score_surface` on CPU and `surfnet.eval.score.summary`. The table uses 100 times the reported fractions. One of these trials is also a [worked example](README.md#comparison). [Coordinate digests and raw scores](extensions.json) include every case. The 13 short trials (all the 40- and 80-cell extensions) have means of 75.13 for the corrected output and 84.60 for GrowPatch. Some 40- and 64-cell context widths lead to the same prediction at the same location because the solver reads the last few approved rows.

Our method uses grayscale CT and the approved edge. GrowPatch also uses a learned surface prediction and normal grids. The w059 L1 trial at 1.9 mm is an example of a serious failure of direct CT propagation. A good result at one site does not establish reliability on the rest of the scroll.

## Recreate the PHerc. 211 images

Run the [211 example](README.md#try-it) first. Use the [Python project installation](../README.md#try-it-on-real-ct) with `pip install -e '.[review]'` and a checkout of [RectoLocalScrollSolvers](https://github.com/nestorvfx/RectoLocalScrollSolvers/tree/54435f432b755469c4214105037507f667dd18f9) at the named revision. From the Scroll Layers root the following reads only the case arrays and the new TIFXYZ, plus the required CT blocks. Use a fresh output directory.

```python
from pathlib import Path
import numpy as np
import tifffile

from bench.guide_panels import surface
from bench.panels import Blocks, xy_crop, overlay
from scroll_layers.volume import PublicScan

upstream = Path("../RectoLocalScrollSolvers")
folder = upstream / "benchmark/finetune_pherc0211/cases/pherc0211__1_extension"
z = np.load(folder / "arrays.npz")
mask = z["K"] | z["S"]
proposal = Path("out/211/corrected.tifxyz")
xyz = np.stack([tifffile.imread(proposal / f"{a}.tif") for a in "xyz"], axis=-1)
base = "https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/"
url = base + "PHerc0211/volumes/20250821151803-9.362um-1.2m-113keV-masked.zarr/0/"
reader = Blocks(PublicScan(url, Path("cache"), fetch=True, workers=6), memory=False)
colors = ["#8ad6ec", "#ffc867", "#66ecc1"]
out = Path("out/sections")
out.mkdir()

for i, grid in enumerate([z["P"], z["E"], xyz]):
    grid = np.where(mask[..., None], grid, -1.).astype(float)
    surf = surface(grid, reader, (12, 44, 84, 150), (360, 530))
    surf.convert("L").save(out / f"recto211-surface-{i}.png")
    for x, y, z0 in [(2752, 5068, 4325), (2720, 5004, 4440)]:
        raw, start, zs = xy_crop(reader, [x, y, z0], 400, 280)
        image = overlay(raw, start, zs, grid, colors[i])
        image.save(out / f"recto211-xy{z0}-{i}.png")
```

The upper view samples the central surface at about five pixels per grid interval. The crop includes the end of the approved band and all 80 new rows along the ragged front. The views use native CT and a fixed 36–178 window. XY crops show 400 × 280 voxels each. We chose the planes to show the turn and the separation after the turn. No projected image, inferred ink or texture synthesis enters these panels. [Data credits and usage terms](../DATA_SOURCES.md).
