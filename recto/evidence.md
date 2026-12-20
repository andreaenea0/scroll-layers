# Evidence for growing a single edge

## Short extensions on PHerc. 139

All 13 trials of 1.9 or 3.8 mm with `kind=extend` in the [authors' 80-case subset](https://github.com/nestorvfx/RectoLocalScrollSolvers/blob/54435f432b755469c4214105037507f667dd18f9/docs/results/subset80.txt) are included. Each trial counts once. Several trials reuse a location with a different context width or growth distance. The two 40-cell L0 trials on w056 and the two on w058 give identical scores for our method because its front uses only the last few measured rows. The larger PHerc. 211 example belongs to a separate dataset.

| Public case | E | G | GF4CmedK | RF | RFS | Draft | Corrected |
|:---|---:|---:|---:|---:|---:|---:|---:|
| `0139_w056__03_extend_side_k64_s40__L0` | 51.66 | 95.87 | 83.40 | 66.50 | 84.38 | 91.09 | 87.21 |
| `0139_w056__04_extend_side_k40_s40__L0` | 51.66 | 95.85 | 80.85 | 82.11 | 85.95 | 91.09 | 87.21 |
| `0139_w056__04_extend_side_k40_s40__L1` | 48.15 | 79.58 | 83.42 | 52.23 | 56.36 | 96.51 | 94.57 |
| `0139_w056__05_extend_side_k40_s80__L0` | 34.74 | 84.73 | 87.47 | 78.30 | 83.53 | 85.69 | 82.67 |
| `0139_w057__04_extend_side_k40_s40__L2` | 42.31 | 80.01 | 91.21 | 65.88 | 68.16 | 71.58 | 69.90 |
| `0139_w057__04_extend_side_k64_s80__L2` | 19.53 | 78.01 | 80.73 | 77.64 | 77.06 | 70.98 | 73.09 |
| `0139_w058__03_extend_side_k64_s40__L0` | 42.43 | 71.20 | 76.61 | 74.63 | 77.10 | 65.08 | 74.07 |
| `0139_w058__04_extend_side_k40_s40__L0` | 42.43 | 71.02 | 77.84 | 78.69 | 80.08 | 65.08 | 74.07 |
| `0139_w058__04_extend_side_k40_s40__L2` | 73.87 | 97.64 | 92.37 | 71.89 | 68.05 | 70.70 | 77.15 |
| `0139_w059__03_extend_side_k64_s40__L1` | 26.16 | 96.78 | 97.12 | 36.27 | 42.19 | 47.19 | 33.79 |
| `0139_w059__04_extend_side_k40_s40__L0` | 25.05 | 88.06 | 84.62 | 74.86 | 82.31 | 94.84 | 92.40 |
| `0139_w059__04_extend_side_k64_s80__L1` | 26.56 | 96.14 | 94.19 | 89.12 | 86.39 | 69.40 | 73.37 |
| `0139_w059__04_extend_side_k64_s80__L2` | 30.43 | 64.89 | 68.16 | 76.33 | 75.90 | 54.36 | 57.24 |
| **Mean** | 39.61 | 84.60 | 84.46 | 71.11 | 74.42 | 74.89 | 75.13 |

The first five columns are reported scores from [GrowPatch and SurfNet](https://github.com/nestorvfx/RectoLocalScrollSolvers/blob/54435f432b755469c4214105037507f667dd18f9/docs/results/scores.jsonl) and the [recto solver](https://github.com/nestorvfx/RectoLocalScrollSolvers/blob/54435f432b755469c4214105037507f667dd18f9/docs/results/scores_recto.jsonl). E is thin plate. G is GrowPatch, the official tracer. GF4CmedK adds a SurfNet correction with a fallback to G. RF and RFS use the authors’ recto method. See [their protocol](https://github.com/nestorvfx/RectoLocalScrollSolvers/blob/54435f432b755469c4214105037507f667dd18f9/docs/SUPPLEMENTARY.md) for all settings. No method is selected on a per-case basis.

We used the [released command](https://github.com/andreaenea0/scroll-layers/tree/9f6e65dbe562ef2cbec66669e7931297ed943180/recto) for the last two columns. For each case we generated the known-only input using the benchmark's `user_inputs`. Run `node recto/extend.cjs 139 PATH_TO_SHEET right N FRESH_OUT --fetch CACHE` with N equal to the number after `_s` in the name. The coordinate images are measured only on the left band. After prediction we checked that the measured coordinates were unchanged and the output covered exactly the union of the known and target masks. We evaluated both outputs with the original `surfnet.eval.score_gpu.score_surface` on CPU and `surfnet.eval.score.summary`. The table uses 100 times the reported fractions. The [worked examples](README.md#comparison) include one of these trials.

Our method uses grayscale CT and the approved edge. GrowPatch also uses a learned surface prediction and normal grids. Use GrowPatch first on PHerc. 139 when these are available. The w059 L1 trial at 1.9 mm is an example of a serious failure of direct CT propagation. A good result at one site does not establish reliability on the rest of the scroll.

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
