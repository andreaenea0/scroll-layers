# Following the CT between winding vertices

[Six surface and XY comparisons](ridge-panels.md) · [Ink evaluation](layer-results.md) · [Frozen test](https://github.com/andreaenea0/scroll-layers/blob/9781cc90fb1b2ed724a0530cee9c5f76b9282f61/recto/stack/ridge-plan.md) · [Every result and mesh digest](ridge.json) · [Reproduce](ridge-plan.md#reproduce-the-comparisons) · [Credits](../../DATA_SOURCES.md)

At **751,963 of 891,076** positions between the original grid vertices of PHerc. 139, the CT-refined prediction crossed within two native voxels of an eligible ATLAS-15k surface. The original prediction did so at 568,250 positions and a local peak detector at 587,075. All 30 preselected intervals had test positions. The refined result won 29 and tied one against each baseline. It passed the [planned comparison](https://github.com/andreaenea0/scroll-layers/blob/9781cc90fb1b2ed724a0530cee9c5f76b9282f61/recto/stack/ridge-plan.md).

**Where the gain comes from.** Applying the same CT operation to a pruned local peak estimate gave the highest pooled score at two voxels, **84.67%**, slightly ahead of 84.39% from the fitted seed. Local plus CT won 20 intervals against the refined fitted seed, lost nine and tied one. Correcting on the original coarse grid alone already reached 81.71%. For tracing, inspect the [actual fibers and sections](ridge-panels.md). For ink, we would keep the original prediction available. The [reader test](layer-results.md) favored that version.

## Reconstruct an interval

Use the repository root and fresh output folders. No GPU or reference patches are required to reconstruct a surface. The first command after installation starts from the fitted seed. The second uses local peaks. Both use the same peak gate and registered w023 and w025 meshes. Each output includes the starting mesh, coarse correction and fine correction.

```sh
python3 -m pip install -r recto/flow/requirements.txt
export OPENBLAS_NUM_THREADS=1
python3 -m recto.stack.ridge 139 23 25 fitted-24 --controls --fetch cache
python3 -m recto.stack.ridge 139 23 25 local-24 --local --controls --fetch cache
```

Open `ridge.tifxyz` in acquisition `20250728140407`. Overlay `original.tifxyz` and `coarse.tifxyz` for comparison. Each fine result keeps the chart of the input, with three subdivisions per axis. The local starting mesh written by the second command has already been pruned. The table's local baseline is the original unpruned estimate.

## Positions between vertices

We ran the [registered scorer](ridge_eval.py) with the pinned [ATLAS-15k release](https://huggingface.co/datasets/Qualzz20/ATLAS-15k/tree/fabd0c5496d5584a5f4c5783ee60d471198e182f). We considered 1,178 allowed patches in this scan and removed 81 entire patches that intersected either development interval. Mesh prediction used only the two flanks, M7 and CT. The [protocol](https://github.com/andreaenea0/scroll-layers/blob/9781cc90fb1b2ed724a0530cee9c5f76b9282f61/recto/stack/ridge-plan.md) defines the rays, angle and endpoint filters and rejection of conflicting depths. Missing intersections count as misses.

Each percentage pair gives **pooled rays / equal interval weights**. Distances are along the common ray in 9.362 µm voxels. Counts in the second column include intersections at any distance.

| Surface | Available | Within 1 (%) | Within 2 (%) | Within 4 (%) | Within 2 count |
|---|---:|---:|---:|---:|---:|
| `midpoint` | 891,070 | 15.65 / 14.31 | 30.33 / 27.75 | 54.12 / 50.00 | 270,303 |
| `local` | 888,949 | 37.53 / 33.57 | 65.88 / 59.23 | 89.34 / 81.41 | 587,075 |
| `review` | 888,180 | 35.91 / 32.11 | 63.77 / 57.47 | 88.80 / 81.04 | 568,250 |
| `coarse` | 887,636 | 61.04 / 54.63 | 81.71 / 74.09 | 90.55 / 82.74 | 728,104 |
| `ridge` | 887,356 | 68.58 / 61.77 | 84.39 / 76.78 | 90.15 / 82.45 | 751,963 |
| `local_ridge` | 886,076 | 68.72 / 61.56 | 84.67 / 76.82 | 90.33 / 82.50 | 754,511 |

Finer sampling beat the coarse correction in 29 intervals at two voxels and tied one. At four voxels the coarse result covered **3,588 more** positions overall. These are correlated rays, often on the same small patch. A public patch can share upstream information with M7. Intervals also share input meshes. Scores apply to the selected footprint.

## The numbered surfaces give a different ranking

This check measures the fraction of **3,498,903 vertices** of the withheld numbered meshes within Euclidean distance of the predicted triangles. Its coverage and target differ from the ATLAS check. The original fitted seed leads at two and four voxels. On this reference the coarse correction beats the finer correction in all 30 cases at two voxels. The [public winding discussion](https://github.com/ScrollPrize/villa/issues/3076) describes disagreements in the traces. Neither test establishes physical sheet identity.

| Surface | Within 2 (%) | Within 4 (%) |
|---|---:|---:|
| `midpoint` | 25.33 / 25.11 | 44.64 / 44.39 |
| `local` | 45.78 / 45.79 | 63.21 / 63.43 |
| `review` | 46.90 / 46.94 | 63.86 / 64.06 |
| `coarse` | 46.52 / 46.47 | 63.80 / 63.92 |
| `ridge` | 45.75 / 45.70 | 63.71 / 63.82 |
| `local_ridge` | 44.90 / 44.85 | 63.08 / 63.21 |

## All 30 PHerc. 139 intervals

The index names the withheld middle winding. Values are percentages within two voxels on ATLAS. The last column gives the median absolute error in voxels on finite ridge crossings. See [the full measurements](ridge.json) for each baseline's median, per-interval numbered recall, profile hashes and mesh hashes.

| Middle | Rays | Midpoint | Local | Review | Coarse | Ridge | Local + CT | Ridge median |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 24 | 24,547 | 25.30 | 59.11 | 57.59 | 82.63 | 85.62 | 85.83 | 0.68 |
| 25 | 40,362 | 29.53 | 61.05 | 59.17 | 79.97 | 83.08 | 83.71 | 0.69 |
| 26 | 27,951 | 31.70 | 64.35 | 59.60 | 81.81 | 84.88 | 85.29 | 0.60 |
| 27 | 6,692 | 22.25 | 53.36 | 53.35 | 65.02 | 68.89 | 68.26 | 0.94 |
| 28 | 46,998 | 24.83 | 63.40 | 62.37 | 81.38 | 84.08 | 84.20 | 0.59 |
| 29 | 39,059 | 38.62 | 66.22 | 64.05 | 81.12 | 84.28 | 85.25 | 0.60 |
| 30 | 33,098 | 27.58 | 62.74 | 61.62 | 78.41 | 81.89 | 82.15 | 0.65 |
| 31 | 18,248 | 27.87 | 54.79 | 52.05 | 70.39 | 73.50 | 74.41 | 0.83 |
| 32 | 27,574 | 31.77 | 66.02 | 66.02 | 81.08 | 84.35 | 83.60 | 0.65 |
| 33 | 21,369 | 37.35 | 59.08 | 56.66 | 71.92 | 75.89 | 76.25 | 0.75 |
| 34 | 5,302 | 34.29 | 58.68 | 57.71 | 73.69 | 77.48 | 77.88 | 0.76 |
| 35 | 10,941 | 38.85 | 62.73 | 59.55 | 74.22 | 76.95 | 77.37 | 0.68 |
| 36 | 20,391 | 30.59 | 62.67 | 61.93 | 81.19 | 84.27 | 83.96 | 0.72 |
| 37 | 26,075 | 35.05 | 65.97 | 64.40 | 83.02 | 86.57 | 86.38 | 0.55 |
| 38 | 32,591 | 26.80 | 69.54 | 67.19 | 85.91 | 88.07 | 88.30 | 0.56 |
| 39 | 39,008 | 32.05 | 70.29 | 67.89 | 82.60 | 84.92 | 85.29 | 0.56 |
| 40 | 44,085 | 24.85 | 60.28 | 57.58 | 72.89 | 76.21 | 77.14 | 0.73 |
| 43 | 31,424 | 31.76 | 67.52 | 66.15 | 83.38 | 85.43 | 85.08 | 0.56 |
| 44 | 38,235 | 25.17 | 65.58 | 63.57 | 82.69 | 85.01 | 85.23 | 0.60 |
| 47 | 846 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 24.64 |
| 48 | 29,575 | 22.17 | 61.98 | 58.58 | 84.30 | 88.00 | 87.89 | 0.63 |
| 49 | 2,908 | 8.63 | 26.44 | 29.30 | 42.19 | 43.95 | 37.93 | 4.74 |
| 51 | 543 | 2.58 | 8.66 | 7.73 | 10.68 | 12.34 | 12.52 | 10.87 |
| 52 | 43,269 | 37.03 | 69.03 | 67.03 | 81.94 | 84.16 | 84.73 | 0.65 |
| 53 | 55,189 | 33.39 | 68.71 | 64.80 | 83.53 | 85.93 | 86.51 | 0.50 |
| 54 | 53,263 | 34.16 | 67.71 | 65.79 | 83.06 | 85.59 | 85.99 | 0.60 |
| 55 | 30,069 | 26.26 | 57.49 | 54.46 | 75.65 | 78.61 | 79.70 | 0.76 |
| 56 | 50,711 | 29.67 | 74.83 | 72.09 | 89.95 | 91.53 | 91.31 | 0.46 |
| 57 | 49,658 | 32.54 | 80.35 | 79.09 | 92.97 | 93.79 | 93.60 | 0.41 |
| 58 | 41,095 | 29.92 | 68.32 | 66.61 | 85.01 | 88.02 | 88.89 | 0.55 |

The 47 interval is a complete miss at two voxels for every method. At 51 only 67 of 543 positions pass with the fitted correction. Both [sections](ridge-panels.md) illustrate a risk when a neighboring sheet produces a plausible texture. A displacement capped at six voxels cannot repair a whole-turn mistake.

Across the 30 separate proposals the fine fitted meshes contain 25,677,607 vertices and 25,416,654 quads. Before pruning, 2,263 cells triggered the local geometry check, including 28 with reversed orientation. Removing affected vertices and fragments removed 18,849 cells and left zero flags. Summing the resulting triangle areas gives 1,094.27 cm² of **predictions**, with possible overlap and incorrect turns. We make no claim of newly unrolled area. The check is local and cannot certify a globally valid embedding.

## Development intervals

These four cases informed the method. They are excluded from every total above. Middle 50 uses the regional selector. The other three use the global gate. The PHerc. 1447 numbers here use the new off-grid rays. The [previous test](atlas.md) used the original grid.

| Middle | Rays | Midpoint | Local | Review | Coarse | Ridge | Local + CT | Ridge median |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 46 | 39,215 | 21.04 | 52.71 | 51.24 | 65.93 | 68.82 | 69.50 | 0.84 |
| 50 | 24,742 | 40.05 | 71.61 | 72.39 | 82.45 | 84.12 | 84.50 | 0.60 |
| 1447 · 59 | 29,029 | 46.32 | 76.92 | 74.50 | 85.39 | 86.50 | 87.34 | 0.66 |
| 1447 · 61 | 25,464 | 25.14 | 60.61 | 60.93 | 67.83 | 69.45 | 68.49 | 0.94 |
