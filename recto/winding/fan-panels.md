# Real CT at the PHerc. 1447 comparison sites

[All scores](fan-results.md#every-reference) · [Rendering code](fan_views.py) · [Selection and test](fan-plan.md) · [Data credits](../../DATA_SOURCES.md)

Each strip has the **ATLAS reference on the left, Scroll Layers in the center and HoloLock on the right**. The first strip uses the raw exports. The second uses the same CT refit on each method’s exports. For each of these four cases we take the single grid with the most two-voxel hits across that reference. It may change after the refit. The XY slices show the selected grids in the same native frame as the reference.

All strips sample native CT on triangles, in the coordinates of the reference. Each reference cell is sampled at four interior locations in these five detailed cases and once in the remaining eleven. The CT window is 36–178 throughout. Candidate values use the intersection with the 16-voxel normal segment, requiring absolute cosine ≥0.60 and a spread of no more than 0.05 voxel. We leave missing or ambiguous samples black. The reference mask excludes cells without support and positions within eight voxels of the edge. Very dark CT can also appear black. These are comparison views, with no generated texture. The numerical test uses original vertices, accepts multiple hits and scores the best distance separately.

The center of each XY crop is the eligible UV sample closest to the componentwise median sample coordinates. Black margins beyond the CT crop are left blank. Blue denotes ATLAS, turquoise Scroll Layers and amber HoloLock. At 436 the HoloLock surface has very little support and does not cross the central view, so both of its sections are identical. These five detailed examples were chosen after scoring. [The other eleven raw surface comparisons](fan-results.md#every-reference) are linked by ID in the results table.

## ATLAS 392 · Highest raw coverage by Scroll Layers

Raw single-grid hits within two voxels are **89.81%** for Scroll Layers and **78.75%** for HoloLock. The XY section is centered at (2432, 3189, 14107).

**Raw surfaces**

![392 reference, moving fan and HoloLock](../../evidence/fan-392-surface.png)

| Reference XY | Scroll Layers XY | HoloLock XY |
|---|---|---|
| ![Reference](../../evidence/fan-392-xy0.png) | ![Moving fan](../../evidence/fan-392-xy1.png) | ![HoloLock](../../evidence/fan-392-xy2.png) |

**Surfaces after the shared CT refit**

![392 reference and both refits](../../evidence/fan-392-refit.png)

| Reference XY | Scroll Layers + CT | HoloLock + CT |
|---|---|---|
| ![Reference](../../evidence/fan-392-xy0.png) | ![Moving fan refit](../../evidence/fan-392-xy3.png) | ![HoloLock refit](../../evidence/fan-392-xy4.png) |

## ATLAS 436 · Lowest raw coverage by Scroll Layers

Raw single-grid hits within two voxels are **18.85%** for Scroll Layers and **0.11%** for HoloLock. The XY section is centered at (2526, 2910, 14203).

**Raw surfaces**

![436 reference, moving fan and HoloLock](../../evidence/fan-436-surface.png)

| Reference XY | Scroll Layers XY | HoloLock XY |
|---|---|---|
| ![Reference](../../evidence/fan-436-xy0.png) | ![Moving fan](../../evidence/fan-436-xy1.png) | ![HoloLock](../../evidence/fan-436-xy2.png) |

**Surfaces after the shared CT refit**

![436 reference and both refits](../../evidence/fan-436-refit.png)

| Reference XY | Scroll Layers + CT | HoloLock + CT |
|---|---|---|
| ![Reference](../../evidence/fan-436-xy0.png) | ![Moving fan refit](../../evidence/fan-436-xy3.png) | ![HoloLock refit](../../evidence/fan-436-xy4.png) |

## ATLAS 526 · Lower middle of our 16 raw scores

Raw single-grid hits within two voxels are **50.18%** for Scroll Layers and **39.34%** for HoloLock. The XY section is centered at (2878, 2958, 14112).

**Raw surfaces**

![526 reference, moving fan and HoloLock](../../evidence/fan-526-surface.png)

| Reference XY | Scroll Layers XY | HoloLock XY |
|---|---|---|
| ![Reference](../../evidence/fan-526-xy0.png) | ![Moving fan](../../evidence/fan-526-xy1.png) | ![HoloLock](../../evidence/fan-526-xy2.png) |

**Surfaces after the shared CT refit**

![526 reference and both refits](../../evidence/fan-526-refit.png)

| Reference XY | Scroll Layers + CT | HoloLock + CT |
|---|---|---|
| ![Reference](../../evidence/fan-526-xy0.png) | ![Moving fan refit](../../evidence/fan-526-xy3.png) | ![HoloLock refit](../../evidence/fan-526-xy4.png) |

## ATLAS 389 · HoloLock covers more of this region

Raw single-grid hits within two voxels are **42.94%** for Scroll Layers and **47.27%** for HoloLock. The XY section is centered at (2408, 2881, 14096).

**Raw surfaces**

![389 reference, moving fan and HoloLock](../../evidence/fan-389-surface.png)

| Reference XY | Scroll Layers XY | HoloLock XY |
|---|---|---|
| ![Reference](../../evidence/fan-389-xy0.png) | ![Moving fan](../../evidence/fan-389-xy1.png) | ![HoloLock](../../evidence/fan-389-xy2.png) |

**Surfaces after the shared CT refit**

![389 reference and both refits](../../evidence/fan-389-refit.png)

| Reference XY | Scroll Layers + CT | HoloLock + CT |
|---|---|---|
| ![Reference](../../evidence/fan-389-xy0.png) | ![Moving fan refit](../../evidence/fan-389-xy3.png) | ![HoloLock refit](../../evidence/fan-389-xy4.png) |

## ATLAS 391 · Larger of the two primary losses

Raw single-grid hits within two voxels are **60.24%** for Scroll Layers and **73.40%** for HoloLock. The XY section is centered at (2418, 3167, 14085).

**Raw surfaces**

![391 reference, moving fan and HoloLock](../../evidence/fan-391-surface.png)

| Reference XY | Scroll Layers XY | HoloLock XY |
|---|---|---|
| ![Reference](../../evidence/fan-391-xy0.png) | ![Moving fan](../../evidence/fan-391-xy1.png) | ![HoloLock](../../evidence/fan-391-xy2.png) |

**Surfaces after the shared CT refit**

![391 reference and both refits](../../evidence/fan-391-refit.png)

| Reference XY | Scroll Layers + CT | HoloLock + CT |
|---|---|---|
| ![Reference](../../evidence/fan-391-xy0.png) | ![Moving fan refit](../../evidence/fan-391-xy3.png) | ![HoloLock refit](../../evidence/fan-391-xy4.png) |
