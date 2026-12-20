# How much do the fibers and the XY section agree?

[30 intervals](ridge-results.md) · [Frozen test](ridge-plan.md) · [Renderer and fixed centers](ridge_views.py) · [Data and licenses](../../DATA_SOURCES.md)

An apparently continuous fiber pattern can come from the wrong sheet. Start with [middle 47](#middle-47) to see this failure, then compare [middle 24](#middle-24).

**First row.** The same chart coordinates on the four triangle meshes, sampled directly in the PHerc. 139 CT with 20 pixels per original grid interval. Black includes gaps in the prediction. All panels use intensity 36 for black and 178 for white. No ink model or image enhancement is involved.

**Second row.** The same native 320 × 200 voxel section displayed at twice its width and height. The colored line follows actual triangle intersections. The white circle marks a projected ATLAS crossing, with the slice rounded to the closest integer z. The percentages under the views apply to **the full interval**, at a tolerance of two voxels.

**Selection after scoring.** We sorted the 30 intervals by the percentage point change from local M7 to the fitted CT result. These are ranks 1–3, 15, 16 and 30, shown by winding index. Within each we chose the 60 × 96 fine-grid window with the most eligible positions, breaking ties in row order. The window uses the reference only. The scores were computed before rendering.

## Middle 24

At the center, both curves reach the same narrow band. The dark swaths on the uncorrected surface recede in the fine CT sampling. The thin diagonal break across the upper half remains.

| Local M7 | Fitted M7 | Fitted + CT | Local + CT |
|---|---|---|---|
| ![w24 local surface](../../evidence/ridge-24-local-surface.png) | ![w24 review surface](../../evidence/ridge-24-review-surface.png) | ![w24 ridge surface](../../evidence/ridge-24-ridge-surface.png) | ![w24 local_ridge surface](../../evidence/ridge-24-local_ridge-surface.png) |
| ![w24 local xy](../../evidence/ridge-24-local-xy.png) | ![w24 review xy](../../evidence/ridge-24-review-xy.png) | ![w24 ridge xy](../../evidence/ridge-24-ridge-xy.png) | ![w24 local_ridge xy](../../evidence/ridge-24-local_ridge-xy.png) |
| 59.11% | 57.59% | 85.62% | 85.83% |

XY at z = 6371. The surface window covers 3,512 of this interval's 24,547 eligible positions.

## Middle 29

At the circled point the layers meet a denser region. Check the fine horizontal structure on either side of the central vertical streak.

| Local M7 | Fitted M7 | Fitted + CT | Local + CT |
|---|---|---|---|
| ![w29 local surface](../../evidence/ridge-29-local-surface.png) | ![w29 review surface](../../evidence/ridge-29-review-surface.png) | ![w29 ridge surface](../../evidence/ridge-29-ridge-surface.png) | ![w29 local_ridge surface](../../evidence/ridge-29-local_ridge-surface.png) |
| ![w29 local xy](../../evidence/ridge-29-local-xy.png) | ![w29 review xy](../../evidence/ridge-29-review-xy.png) | ![w29 ridge xy](../../evidence/ridge-29-ridge-xy.png) | ![w29 local_ridge xy](../../evidence/ridge-29-local_ridge-xy.png) |
| 66.22% | 64.05% | 84.28% | 85.25% |

XY at z = 6248. The surface window covers 3,483 of this interval's 39,059 eligible positions.

## Middle 32

Several closely spaced bands enter the section at the left. The interruption near the center persists in the fine surface view.

| Local M7 | Fitted M7 | Fitted + CT | Local + CT |
|---|---|---|---|
| ![w32 local surface](../../evidence/ridge-32-local-surface.png) | ![w32 review surface](../../evidence/ridge-32-review-surface.png) | ![w32 ridge surface](../../evidence/ridge-32-ridge-surface.png) | ![w32 local_ridge surface](../../evidence/ridge-32-local_ridge-surface.png) |
| ![w32 local xy](../../evidence/ridge-32-local-xy.png) | ![w32 review xy](../../evidence/ridge-32-review-xy.png) | ![w32 ridge xy](../../evidence/ridge-32-ridge-xy.png) | ![w32 local_ridge xy](../../evidence/ridge-32-local_ridge-xy.png) |
| 66.02% | 66.02% | 84.35% | 83.60% |

XY at z = 3602. The surface window covers 4,841 of this interval's 27,574 eligible positions.

## Middle 47

All methods miss all 846 test positions within two voxels. In this example a refined surface still shows horizontal fibers, while the section clearly puts its trace below the circled crossing.

| Local M7 | Fitted M7 | Fitted + CT | Local + CT |
|---|---|---|---|
| ![w47 local surface](../../evidence/ridge-47-local-surface.png) | ![w47 review surface](../../evidence/ridge-47-review-surface.png) | ![w47 ridge surface](../../evidence/ridge-47-ridge-surface.png) | ![w47 local_ridge surface](../../evidence/ridge-47-local_ridge-surface.png) |
| ![w47 local xy](../../evidence/ridge-47-local-xy.png) | ![w47 review xy](../../evidence/ridge-47-review-xy.png) | ![w47 ridge xy](../../evidence/ridge-47-ridge-xy.png) | ![w47 local_ridge xy](../../evidence/ridge-47-local_ridge-xy.png) |
| 0.00% | 0.00% | 0.00% | 0.00% |

XY at z = 4863. The surface window covers 322 of this interval's 846 eligible positions.

## Middle 51

The green line follows a dark gap to the right of the circled band. In this interval the fitted CT correction only reaches 67 of 543 test points within two voxels.

| Local M7 | Fitted M7 | Fitted + CT | Local + CT |
|---|---|---|---|
| ![w51 local surface](../../evidence/ridge-51-local-surface.png) | ![w51 review surface](../../evidence/ridge-51-review-surface.png) | ![w51 ridge surface](../../evidence/ridge-51-ridge-surface.png) | ![w51 local_ridge surface](../../evidence/ridge-51-local_ridge-surface.png) |
| ![w51 local xy](../../evidence/ridge-51-local-xy.png) | ![w51 review xy](../../evidence/ridge-51-review-xy.png) | ![w51 ridge xy](../../evidence/ridge-51-ridge-xy.png) | ![w51 local_ridge xy](../../evidence/ridge-51-local_ridge-xy.png) |
| 8.66% | 7.73% | 12.34% | 12.52% |

XY at z = 3936. The surface window covers 238 of this interval's 543 eligible positions.

## Middle 57

This interval had a modest gain in percentage points but a high final score. The lower right cutout shows where the chart lacks support.

| Local M7 | Fitted M7 | Fitted + CT | Local + CT |
|---|---|---|---|
| ![w57 local surface](../../evidence/ridge-57-local-surface.png) | ![w57 review surface](../../evidence/ridge-57-review-surface.png) | ![w57 ridge surface](../../evidence/ridge-57-ridge-surface.png) | ![w57 local_ridge surface](../../evidence/ridge-57-local_ridge-surface.png) |
| ![w57 local xy](../../evidence/ridge-57-local-xy.png) | ![w57 review xy](../../evidence/ridge-57-review-xy.png) | ![w57 ridge xy](../../evidence/ridge-57-ridge-xy.png) | ![w57 local_ridge xy](../../evidence/ridge-57-local_ridge-xy.png) |
| 80.35% | 79.09% | 93.79% | 93.60% |

XY at z = 3273. The surface window covers 4,547 of this interval's 49,658 eligible positions.

## Recreate a comparison

Install the [solver requirements](../flow/requirements.txt) and Pillow, then use a new directory. Replace 24 with any index above. The renderer recomputes all four surfaces and writes the grayscale views, sections and the geometry digests.

```sh
python3 -m pip install Pillow
OPENBLAS_NUM_THREADS=1 python3 -m recto.stack.ridge_views 24 panels24 --fetch cache
```
