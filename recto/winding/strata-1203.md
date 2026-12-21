# PHerc. 1203 with a common depth coordinate

**The ten-mark transfer check failed.** On the eight bands outside development, Strata recovered 72,385 of 261,799 interior reference positions within four voxels (27.65%). [Folio](folio-1203.md) recovered 86,601 (33.08%) with the same ten marks per band. Mean distance rose from 9.91 to 11.39 voxels. Strata won two of eight bands. It lost all five at Z 6400, despite winning all six during development at Z 6848.

There is a use case for [Strata](strata.md) when a reviewer can mark more rows. With **45 marks** per transfer band the within-four rate reached **69.91%**, against 47.81% with direct interpolation at the same sites. Even after excluding the neighborhoods of these marks the comparison was **65.68% vs 42.02%**. The multi-row comparison is against bilinear interpolation of Y. We did not test a multi-row version of Folio.

[Fixed plan](https://github.com/andreaenea0/scroll-layers/blob/a154bc1205a521808d50f2d0db8e1f876f0abdda/recto/winding/strata.md#fixed-follow-up) · [Results and diagnostics](strata-1203.json) · [Reproduce](strata.md#fixed-follow-up) · [Scoring code](strata_transfer.py)

## By guide budget

Distances are in native voxels at equal Z within the original X interval. The thresholds are cumulative. Each band has 10, 25 or 45 requested marks on a rectangular grid. Missing optional marks are filled from four corners. We count only the supplied marks. Positions are spatially dependent and the marks are simulated from the public meshes. All bands remain in the tables.

### Original interior

At least 40 voxels in Z from the two ends of the band. Includes neighborhoods of extra marks.

| Set | Budget | Marks used | Sites | ≤2 | ≤4 | ≤8 | ≤4 rate | Mean | Linear ≤4 | Linear mean |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Development | 10 | 60 | 190,630 | 35,790 | 69,057 | 121,088 | 36.23% | 7.61 | 2,620 | 80.08 |
| Development | 25 | 145 | 190,630 | 63,365 | 109,939 | 164,595 | 57.67% | 4.35 | 44,038 | 12.17 |
| Development | 45 | 263 | 190,630 | 88,156 | 141,928 | 179,267 | 74.45% | 3.09 | 62,221 | 8.68 |
| Transfer | 10 | 80 | 261,799 | 38,027 | 72,385 | 127,393 | 27.65% | 11.39 | 20,920 | 42.77 |
| Transfer | 25 | 200 | 261,799 | 77,973 | 136,924 | 203,401 | 52.30% | 5.47 | 86,602 | 10.12 |
| Transfer | 45 | 360 | 261,799 | 109,218 | 183,028 | 238,415 | 69.91% | 3.44 | 125,173 | 5.99 |

### At least 40 voxels in XZ from every supplied mark

This secondary comparison uses a different set of locations at each budget. Both methods have the same mask within each row.

| Set | Budget | Marks used | Sites | ≤2 | ≤4 | ≤8 | ≤4 rate | Mean | Linear ≤4 | Linear mean |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Development | 10 | 60 | 190,630 | 35,790 | 69,057 | 121,088 | 36.23% | 7.61 | 2,620 | 80.08 |
| Development | 25 | 145 | 169,306 | 50,642 | 91,688 | 143,576 | 54.16% | 4.63 | 34,999 | 12.90 |
| Development | 45 | 263 | 148,023 | 62,148 | 104,831 | 137,410 | 70.82% | 3.38 | 41,482 | 9.56 |
| Transfer | 10 | 80 | 261,799 | 38,027 | 72,385 | 127,393 | 27.65% | 11.39 | 20,920 | 42.77 |
| Transfer | 25 | 200 | 232,063 | 60,747 | 112,125 | 174,574 | 48.32% | 5.88 | 66,959 | 10.89 |
| Transfer | 45 | 360 | 202,783 | 74,494 | 133,192 | 181,158 | 65.68% | 3.79 | 85,204 | 6.66 |

## Order checks

At ten marks, the ordering at the sites was consistent for 12 of 15 development pairs and 11 of 13 transfer pairs. **All 23 retained strict order at every output sample**. The other five pairs already had inconsistent guidance. With 25 and 45 requested marks the counts were 12 of 15 and 10 of 13. Every consistent pair remained strictly ordered. No pair was removed. A consistent order says nothing about whether adjacent surfaces have the correct identities.

No Strata grid had opposing triangles within a quad or opposing adjacent normals in the two [local checks](folio.py). The largest mark discrepancy over all fits was under 0.00025 voxels. We wrote and reread the six development grids at ten marks as float32 TIFXYZ, retaining every coordinate exactly. The graph assumption excludes projection folds by construction and is unsuitable for a sheet bending back along the same Y ray.

## Within four voxels by band

The six bands at Z 6848 are development data. The source [CT and auto-grown references](folio.md#fixed-transfer-test) are public. Aggregate outputs cover the earlier two-row baseline and all three settings of the new method.

| Start Z | Reference | Sites | Folio 10 | Strata 10 | Strata 25 | Strata 45 |
|---|---|---:|---:|---:|---:|---:|
| 6400 | 20250923163217042 | 32,725 | 10,968 | 7,732 | 13,354 | 17,863 |
| 6848 | 20250923163217042 | 28,369 | 8,836 | 13,513 | 16,164 | 21,954 |
| 7296 | 20250923163217042 | 32,724 | 4,086 | 13,467 | 17,402 | 22,993 |
| 6400 | 20250923163219195 | 32,725 | 15,314 | 8,621 | 14,950 | 23,332 |
| 6848 | 20250923163219195 | 31,361 | 5,137 | 10,142 | 17,294 | 22,464 |
| 7296 | 20250923163219195 | 32,725 | 4,245 | 7,623 | 12,710 | 18,793 |
| 6400 | 20250923163223390 | 32,725 | 10,065 | 8,937 | 17,432 | 24,474 |
| 6848 | 20250923163223390 | 32,725 | 7,733 | 14,761 | 20,779 | 25,809 |
| 6400 | 20250923163227956 | 32,725 | 13,149 | 7,787 | 23,858 | 25,944 |
| 6848 | 20250923163227956 | 32,725 | 5,978 | 10,534 | 21,468 | 25,172 |
| 6400 | 20250923163230146 | 32,725 | 18,203 | 8,567 | 21,840 | 29,045 |
| 6848 | 20250923163230146 | 32,725 | 6,148 | 6,904 | 18,392 | 24,276 |
| 7296 | 20250923163230146 | 32,725 | 10,571 | 9,651 | 15,378 | 20,584 |
| 6848 | 20250923163231537 | 32,725 | 8,048 | 13,203 | 15,842 | 22,253 |

[Credits and data terms](../../DATA_SOURCES.md)
