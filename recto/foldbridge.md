# Correcting a VC3D FoldBridge walk

The [native command](native.md) also works directly on proposals from [VC3D’s edge walker](https://github.com/ScrollPrize/villa/blob/728f25be9a086c530cfaed82836b3da0036dc1db/volume-cartographer/apps/VC3D/cli/vc_extend_edge.cpp). We tested all 13 short PHerc. 139 examples from the [44-trial comparison](carry.md). The input here is a **FoldBridge walk on the M7 surface prediction**. Its score went from **78.84 to 83.37** with the same CT refit. Nine improved and four regressed. The refit adjusted all 39,884 new vertices and left the 116 missing positions empty. We verified all approved float32 coordinates against their inputs.

This is a transfer check on development sites. Two target masks appear twice with different widths of measured context. Counting each target once leaves 11 runs with means 78.40 and 81.71. In the original 13 trials, GrowPatch alone averaged 84.60 and GrowPatch followed by the same correction averaged 92.09. Use the latter on these fine-grid patches when the full prediction and normal grids are available.

| Case | New points | Score, before → after | Within one voxel (%) | Missed or far (%) |
|:---|---:|---:|---:|---:|
| `0139_w056__03_extend_side_k64_s40__L0` | 1600 / 1600 | 88.62 → 87.84 | 50.06 → 40.88 | 9.75 → 9.88 |
| `0139_w056__04_extend_side_k40_s40__L0` | 1600 / 1600 | 88.62 → 87.84 | 50.06 → 40.88 | 9.75 → 9.88 |
| `0139_w056__04_extend_side_k40_s40__L1` | 1600 / 1600 | 84.30 → 86.21 | 43.19 → 43.31 | 11.62 → 11.00 |
| `0139_w056__05_extend_side_k40_s80__L0` | 6284 / 6400 | 81.24 → 78.07 | 52.31 → 35.53 | 13.94 → 13.44 |
| `0139_w057__04_extend_side_k40_s40__L2` | 1600 / 1600 | 79.15 → 87.06 | 20.13 → 45.94 | 9.44 → 5.44 |
| `0139_w057__04_extend_side_k64_s80__L2` | 6400 / 6400 | 74.18 → 79.50 | 27.86 → 41.36 | 16.73 → 14.28 |
| `0139_w058__03_extend_side_k64_s40__L0` | 1600 / 1600 | 73.85 → 97.20 | 12.69 → 49.31 | 0.31 → 0.00 |
| `0139_w058__04_extend_side_k40_s40__L0` | 1600 / 1600 | 73.85 → 97.20 | 12.69 → 49.31 | 0.31 → 0.00 |
| `0139_w058__04_extend_side_k40_s40__L2` | 1600 / 1600 | 85.49 → 85.99 | 33.87 → 43.44 | 9.62 → 8.25 |
| `0139_w059__03_extend_side_k64_s40__L1` | 1600 / 1600 | 72.14 → 73.46 | 33.31 → 40.62 | 25.50 → 22.12 |
| `0139_w059__04_extend_side_k40_s40__L0` | 1600 / 1600 | 91.56 → 88.46 | 30.50 → 38.06 | 0.56 → 0.69 |
| `0139_w059__04_extend_side_k64_s80__L1` | 6400 / 6400 | 70.82 → 70.95 | 37.92 → 37.11 | 25.83 → 24.42 |
| `0139_w059__04_extend_side_k64_s80__L2` | 6400 / 6400 | 61.05 → 64.07 | 22.69 → 19.13 | 28.03 → 24.84 |

“Missed or far” includes uncovered targets and absolute normal errors at or above half the winding spacing. The fraction can fall even when the score decreases. On winding 56, for instance, the refit reduces some extreme deviations on the 80-wide case but leaves more moderately displaced points.

## Reproduce

Use the [benchmark inputs and CT](refit.md#reproduce-one-trial-or-the-full-set) with the public M7 prediction and `VC3D-728f25b-2026-12-18-linux-x86_64.AppImage` (SHA-256 c1d48d6e8c8ce1e95960c402e84526fee4328cd269bf678673cdb67ef02c0267). Use the same `inputs/sheet` before growth, without resampling. Set `N` to 40 or 80 from the case name. `M7` below names the complete Zarr directory including its suffix.

```sh
vc_extend_edge --input inputs/sheet --output walked.tifxyz \
  --normals-volume "$M7" --sides right --cells 10 --rounds "$((N / 10))" \
  --threads 1 --walk-mode foldbridge --foldbridge-preset m7
node "$LAYERS/recto/revise.cjs" 139 inputs/sheet walked.tifxyz right \
  revised --fetch ct-cache --carry
python benchmark/score_surface.py --case "$CASE" --device cpu \
  walked.tifxyz revised/review.tifxyz
```

All requested positions remain in the denominator, even where the walker stopped early. Neither method reads the reference on the target region. We used the original evaluator on CPU. [Run measurements and digests](foldbridge.json) · [Data credits](../DATA_SOURCES.md)
