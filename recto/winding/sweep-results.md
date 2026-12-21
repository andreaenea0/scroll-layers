# Matched M7 comparison on PHerc. 139

[Original protocol](https://github.com/andreaenea0/scroll-layers/blob/2b23df33e06b96750fb162c43261ff29102179bf/recto/winding/sweep-plan.md) · [All results](sweep-results.json) · [Top 80](sweep-cap.json) · [CT comparison protocol](sweep-panels.md) · [CT correction](drift.md)

**HerculeX Trace leads on this box.** Using one exported grid per ATLAS patch, Scroll Layers reaches an average of **69.87%** of eligible vertices within two voxels. Our run of [Trace](https://github.com/adambetka2/HerculeX/tree/d1d5c6cf2c4ebc9788efed03323bdba34d4bea52) reaches **71.28%**. We lead on 34 of 75 patches and 4 of 37 registered surfaces. We missed the decision rule on both sets.

Both tools started from exactly the same 192 × 3456 × 3456 M7 array. Our Sweep produced 394 grids totaling 76.55 cm². Trace produced 329 totaling 77.10 cm². Neither total accounts for duplicated coverage. We choose the best grid after seeing each reference, independently at each tolerance. This tests how much one grid can cover, given an ideal choice. An operator still has to find the right grid.

## Where the difference comes from

The two grids at the **median ATLAS difference**, part 2 patch 471, have similar gaps and similar texture. [The comparison program](sweep-panels.md) samples CT on the meshes before and after the [optional correction](drift.md). The second experiment was developed after scoring and uses additional CT data. In the corrected runs, single-grid coverage rises to 81.47% for Sweep and 84.39% for Trace on ATLAS. Coverage falls on the registered meshes. Multiple depths become more common.

## All exports

Percentages are unweighted means over references. Counts pool all 981,392 ATLAS or 123,151 registered positions, with missing positions counted as failures. Patches can overlap. A spread above 0.05 voxel signals distinct depths on the same ray. It need not indicate an error.

| Target | Measure (voxels) | Sweep | Trace | Wins / ties / losses for Sweep | Sweep count | Trace count |
|---|---|---:|---:|---:|---:|---:|
| ATLAS | Best grid ≤2 | 69.87% | 71.28% | 34 / 0 / 41 | 703,576 | 713,239 |
| ATLAS | Best grid ≤4 | 89.29% | 91.67% | 24 / 4 / 47 | 893,076 | 911,453 |
| ATLAS | Any grid ≤1 | 42.05% | 42.71% | 31 / 1 / 43 | 419,737 | 424,194 |
| ATLAS | Any grid ≤2 | 70.83% | 72.26% | 33 / 0 / 42 | 709,869 | 721,982 |
| ATLAS | Any grid ≤4 | 90.96% | 93.24% | 23 / 4 / 48 | 904,329 | 924,677 |
| ATLAS | Any grid ≤8 | 95.86% | 97.84% | 26 / 4 / 45 | 944,431 | 961,983 |
| ATLAS | Spread >0.05 within 4 | 0.03% | 0.25% | – | 246 | 1,477 |
| Registered | Best grid ≤2 | 49.11% | 56.47% | 4 / 0 / 33 | 58,939 | 68,191 |
| Registered | Best grid ≤4 | 62.06% | 71.59% | 5 / 0 / 32 | 74,032 | 85,931 |
| Registered | Any grid ≤1 | 41.50% | 42.98% | 0 / 1 / 36 | 51,420 | 53,260 |
| Registered | Any grid ≤2 | 65.70% | 67.76% | 1 / 0 / 36 | 80,910 | 83,450 |
| Registered | Any grid ≤4 | 84.01% | 86.57% | 1 / 0 / 36 | 102,899 | 106,089 |
| Registered | Any grid ≤8 | 93.46% | 95.84% | 0 / 0 / 37 | 114,484 | 117,460 |
| Registered | Spread >0.05 within 4 | 0.05% | 0.45% | – | 56 | 548 |

## Largest 80 grids by triangle area

The 80 selected grids cover 63.71 cm² for Sweep and 68.37 cm² for Trace by summed triangle area. The lead for Trace persists.

| Target | Measure (voxels) | Sweep | Trace | Wins / ties / losses for Sweep | Sweep count | Trace count |
|---|---|---:|---:|---:|---:|---:|
| ATLAS | Best grid ≤2 | 68.07% | 71.28% | 34 / 0 / 41 | 694,513 | 713,239 |
| ATLAS | Best grid ≤4 | 86.96% | 91.67% | 24 / 4 / 47 | 880,995 | 911,453 |
| ATLAS | Any grid ≤1 | 40.64% | 42.71% | 30 / 1 / 44 | 412,468 | 424,113 |
| ATLAS | Any grid ≤2 | 68.36% | 72.25% | 33 / 0 / 42 | 697,304 | 721,855 |
| ATLAS | Any grid ≤4 | 87.63% | 93.22% | 22 / 4 / 49 | 886,800 | 924,451 |
| ATLAS | Any grid ≤8 | 92.59% | 97.81% | 24 / 4 / 47 | 928,164 | 961,732 |
| ATLAS | Spread >0.05 within 4 | 0.02% | 0.25% | – | 190 | 1,477 |
| Registered | Best grid ≤2 | 49.11% | 56.47% | 4 / 0 / 33 | 58,939 | 68,191 |
| Registered | Best grid ≤4 | 62.06% | 71.59% | 5 / 0 / 32 | 74,032 | 85,931 |
| Registered | Any grid ≤1 | 40.20% | 42.24% | 3 / 0 / 34 | 49,737 | 52,380 |
| Registered | Any grid ≤2 | 63.35% | 66.46% | 3 / 0 / 34 | 77,863 | 81,896 |
| Registered | Any grid ≤4 | 80.72% | 84.87% | 3 / 0 / 34 | 98,608 | 104,030 |
| Registered | Any grid ≤8 | 89.86% | 94.13% | 3 / 0 / 34 | 109,812 | 115,366 |
| Registered | Spread >0.05 within 4 | 0.03% | 0.39% | – | 39 | 474 |

## Does grouping components change the outcome?

As a follow-up we split each Trace export into edge-connected sets of complete quads. This produces 385 grids. Best-grid coverage within two voxels is unchanged at 71.28% on ATLAS and changes from 56.47% to 55.91% on registered surfaces. In a separate check, keeping only cells with all four quality codes equal to 1 gives 64.88% and 50.84%. This removes interpolated parts of the competitor’s intended output. The primary comparison includes those parts.

Follow the [reproduction steps](sweep-plan.md#reproduce) to run both methods. Then run the optional checks.

```sh
python3 -m recto.winding.trace_parts TRACE sensitivity --fetch cache --atlas atlas
```

Each `run_file_sha256` hashes the corresponding complete run file with its original serialization. The summaries keep per-reference counts and winning grid names. Formatting and timings can change the run-file digest. To compare geometry use the per-grid SHA-256 values produced by the [scorer](fan_test.py).

[Data credits and terms](../../DATA_SOURCES.md)
