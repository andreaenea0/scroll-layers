# CPU flattening on 111 external meshes from 28 scrolls

[Protocol committed before this run](https://github.com/andreaenea0/scroll-layers/blob/3fb0c5a2b3df1d26338f968f98708ee536ae9077/recto/winding/rectify.md#external-evaluation-plan) · [Per-crop results](atlas-fit.csv) · [Code](atlas_fit.py) · [Try your own segment](rectify.md)

**Rectify needed 5.119 seconds in total to fit the 111 maps. Stock libigl SLIM needed 410.538 seconds for 50 iterations.** SLIM at 50 iterations had slightly lower distortion. The difference in area-weighted RMS log stretch was 0.00002445, below the preset absolute tolerance of 0.0001. All 111 pairs finished, with Rectify faster on every pair even at the five-iteration checkpoint.

The timed operation is the fit of a flat map to a supplied **80 × 80 grid of vertices**. File I/O, scoring, rasterization, CT and compilation are excluded. [Flatboi in VC3D](https://github.com/ScrollPrize/villa/blob/728f25be9a086c530cfaed82836b3da0036dc1db/volume-cartographer/libs/flatboi/flatboi.cpp) uses the same symmetric Dirichlet objective, with a different build of libigl and an optimized solver. These times describe the stock Python implementation used in the test. They do not predict the speedup of an integrated VC3D tool.

| Fit | Total seconds | Median ms | Total time / Rectify | RMS log stretch | Symmetric excess | Area within 10% |
|---|---:|---:|---:|---:|---:|---:|
| Rectify | 5.119 | 44.8 | 1.00 | 0.01986471 | 0.00323527 | 99.047% |
| SLIM 5 | 53.592 | 473.2 | 10.47 | 0.02027737 | 0.00337863 | 99.039% |
| SLIM 10 | 93.231 | 824.1 | 18.21 | 0.01994233 | 0.00326318 | 99.046% |
| SLIM 20 | 172.283 | 1527.2 | 33.65 | 0.01985172 | 0.00323225 | 99.047% |
| SLIM 50 | 410.538 | 3628.3 | 80.20 | 0.01984026 | 0.00322791 | 99.048% |

Each SLIM run was timed cumulatively with one initialization. The first five iterations already took 10.47 times the total Rectify time. Both methods have free boundaries. Both saw the same source triangles. Rectify starts with a single affine fit to the mean metric, uses eight face rotation updates, then up to twelve L-BFGS updates. SLIM starts from the pitch-two source lattice. We alternate which method goes first. We set OpenMP, MKL and OpenBLAS to one thread each. The server was shared with other calculations. Treat absolute times as indicative, especially for small patches.

For the two principal stretches *u* and *v*, RMS log stretch is the square root of the mean of log²(*u*) and log²(*v*), weighted by original 3D triangle area. Symmetric excess is the area-weighted mean of (*u* − 1/*u*)² + (*v* − 1/*v*)². The final column requires **both** stretches to lie in [0.9, 1.1].

## Where the methods differ

For 108 of 111 crops, the absolute RMS log difference was at most 0.0001 even **per crop**. The aggregate tolerance does not hold locally everywhere.

| Scroll | Shard / row | Rectify | SLIM 50 |
|---|---:|---:|---:|
| PHerc0306B | 5 / 677 | 0.042298 | 0.042143 |
| PHerc0841 | 11 / 662 | 0.041032 | 0.040791 |
| PHerc1451 | 17 / 127 | 0.048594 | 0.047946 |

**Separate test of the export path.** We passed the same 111 inputs through `rectify.rectify`, including the normal and inverse-map checks, without CT. It returned 90 maps covering 2,277,445 pixel positions. It stopped before export on 21 inputs where at least one original triangle disagreed with the smoothed normal. This can indicate a fold or unresolved curvature. All three rows above were among the stops. The fixed comparison includes their coordinate fits. A fast fit alone is insufficient evidence that a patch is safe to sample.

## All scrolls

The [Qualzz20 ATLAS-15k release](https://huggingface.co/datasets/Qualzz20/ATLAS-15k/tree/fabd0c5496d5584a5f4c5783ee60d471198e182f) contained 12,868 eligible patches in the public bucket. 12,832 had room for at least one solid 80 × 80 window. The other 36 all came from PHerc. 800. We ordered eligible IDs by hash within scrolls and kept at most four per scroll. PHerc. 268 had only three. The second column gives crops possible / eligible before selection. Last column counts the separate export stops.

| Scroll | Available | Pairs | Rectify s | SLIM 50 s | Rectify RMS | SLIM 50 RMS | Stops |
|---|---:|---:|---:|---:|---:|---:|---:|
| PHerc0009B | 189/189 | 4 | 0.182 | 14.660 | 0.022738 | 0.022738 | 2 |
| PHerc0125 | 739/739 | 4 | 0.179 | 14.442 | 0.021182 | 0.021182 | 1 |
| PHerc0139 | 1178/1178 | 4 | 0.179 | 14.540 | 0.010632 | 0.010632 | 0 |
| PHerc0175A | 1323/1323 | 4 | 0.179 | 14.483 | 0.013261 | 0.013261 | 0 |
| PHerc0175B | 101/101 | 4 | 0.179 | 14.843 | 0.017602 | 0.017602 | 0 |
| PHerc0191 | 34/34 | 4 | 0.180 | 14.667 | 0.020307 | 0.020307 | 1 |
| PHerc0211 | 101/101 | 4 | 0.179 | 14.593 | 0.013699 | 0.013699 | 0 |
| PHerc0257 | 27/27 | 4 | 0.180 | 14.638 | 0.026895 | 0.026895 | 1 |
| PHerc0268 | 3/3 | 3 | 0.134 | 10.840 | 0.011625 | 0.011625 | 0 |
| PHerc0306B | 1131/1131 | 4 | 0.184 | 14.527 | 0.023936 | 0.023866 | 1 |
| PHerc0343 | 67/67 | 4 | 0.179 | 14.532 | 0.019080 | 0.019080 | 0 |
| PHerc0358 | 73/73 | 4 | 0.179 | 14.499 | 0.013027 | 0.013027 | 1 |
| PHerc0483A | 75/75 | 4 | 0.179 | 14.466 | 0.016375 | 0.016375 | 0 |
| PHerc0483B | 27/27 | 4 | 0.180 | 14.626 | 0.023120 | 0.023120 | 1 |
| PHerc0490A | 9/9 | 4 | 0.180 | 14.648 | 0.030464 | 0.030455 | 3 |
| PHerc0490B | 38/38 | 4 | 0.200 | 14.757 | 0.024631 | 0.024631 | 1 |
| PHerc0800 | 1787/1823 | 4 | 0.178 | 14.493 | 0.015996 | 0.015996 | 0 |
| PHerc0813 | 368/368 | 4 | 0.178 | 14.614 | 0.015556 | 0.015553 | 0 |
| PHerc0814 | 614/614 | 4 | 0.179 | 14.562 | 0.009386 | 0.009386 | 0 |
| PHerc0826 | 391/391 | 4 | 0.178 | 14.358 | 0.014421 | 0.014421 | 0 |
| PHerc0841 | 541/541 | 4 | 0.181 | 14.649 | 0.025345 | 0.025246 | 2 |
| PHerc0846A | 581/581 | 4 | 0.179 | 14.502 | 0.024315 | 0.024315 | 2 |
| PHerc0846B | 504/504 | 4 | 0.179 | 14.492 | 0.020833 | 0.020833 | 1 |
| PHerc1203 | 533/533 | 4 | 0.178 | 14.608 | 0.010891 | 0.010891 | 0 |
| PHerc1218 | 618/618 | 4 | 0.188 | 14.676 | 0.025541 | 0.025540 | 2 |
| PHerc1447 | 1282/1282 | 4 | 0.178 | 14.423 | 0.005965 | 0.005965 | 0 |
| PHerc1451 | 6/6 | 4 | 0.188 | 14.398 | 0.029219 | 0.028942 | 1 |
| PHerc1545 | 492/492 | 4 | 0.282 | 21.003 | 0.018105 | 0.018105 | 1 |

## Reproduce

From the repository root on Linux with Python 3.12 and a C++17 compiler, use a fresh output directory and about 9 GB of cache.

```sh
python3 -m pip install -r recto/flow/requirements.txt libigl==2.6.1 pyarrow==21.0.0
python3 -m unittest recto.winding.test_paper
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -m recto.winding.atlas_fit trial --atlas atlas-cache --fetch
```

`selection.json` fixes the sample. The numbered JSONs list the five timing and distortion records on each pair. The [CSV](atlas-fit.csv) includes the additional `normal_check` from the export check. To repeat that check with the same cache, use the following snippet after building the kernels.

```python
from pathlib import Path
import numpy as np
from recto.winding.atlas_fit import select
from recto.winding.rectify import rectify

for m, p in select(Path("atlas-cache"))[0]:
    try:
        *_, report = rectify(p, np.array([0.5, 0.5]))
        print(m["digest"], report["valid"])
    except ValueError as exc:
        print(m["digest"], exc)
```

The test measures computational cost and deformation of supplied meshes. It does not evaluate whether those meshes follow the correct layer, whether fibers are continuous, or whether ink can be read.
