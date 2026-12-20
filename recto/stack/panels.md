# What happens to the fibers?

[Whole-surface scores](results.md) · [Prediction and controls](README.md) · [Image sources](../../DATA_SOURCES.md)

At each location the first row samples the **same rays** at the four mesh intersections. The second row shows each mesh cutting the **same XY slice** through the center of the gap. Cyan is the withheld reference, amber the two-step VC3D result, pink local M7 and green the middle output of the joint fit.

We selected these windows after seeing the geometry, including large gains, a closer comparison and failures. The crops illustrate different outcomes. Use the complete targets for quantitative comparisons.

Each top view spans 42 × 26 cells at 16 × 16 samples per cell. Rays can extend eight native voxels past either flank. A missing intersection or incomplete bracket is black. Dark CT can also appear black. Each bottom view shows 336 × 208 native pixels enlarged 2×. Every view is clipped linearly at 36 and 178. All texture is sampled from the original CT. The displays contain no ink predictions or texture synthesis.

## 1. PHerc. 1447, w060, Z 13213

The proposal follows much of the upper transverse band and the central vertical fibers. There are two rectangular holes in the lower part. The amber line takes a different route through the middle.

| Published | VC3D out | Local M7 | Scroll Layers |
|:---:|:---:|:---:|:---:|
| ![Window 1, Published, surface](../../evidence/stack1-surface-0.png) | ![Window 1, VC3D out, surface](../../evidence/stack1-surface-1.png) | ![Window 1, Local M7, surface](../../evidence/stack1-surface-2.png) | ![Window 1, Scroll Layers, surface](../../evidence/stack1-surface-3.png) |
| ![Window 1, Published, xy](../../evidence/stack1-xy-0.png) | ![Window 1, VC3D out, xy](../../evidence/stack1-xy-1.png) | ![Window 1, Local M7, xy](../../evidence/stack1-xy-2.png) | ![Window 1, Scroll Layers, xy](../../evidence/stack1-xy-3.png) |

The center in native XYZ is (4099, 2633, 13213). Source row 150, column 149 on w058. Ray hits in column order out of 279,552 are 279,552 / 279,552 / 279,552 / 271,872.

## 2. PHerc. 1447, w060, Z 12385

The two M7 methods look similar. Both lose the continuous band near the top of the reference. The small bright features around the center are visible in both.

| Published | VC3D out | Local M7 | Scroll Layers |
|:---:|:---:|:---:|:---:|
| ![Window 2, Published, surface](../../evidence/stack2-surface-0.png) | ![Window 2, VC3D out, surface](../../evidence/stack2-surface-1.png) | ![Window 2, Local M7, surface](../../evidence/stack2-surface-2.png) | ![Window 2, Scroll Layers, surface](../../evidence/stack2-surface-3.png) |
| ![Window 2, Published, xy](../../evidence/stack2-xy-0.png) | ![Window 2, VC3D out, xy](../../evidence/stack2-xy-1.png) | ![Window 2, Local M7, xy](../../evidence/stack2-xy-2.png) | ![Window 2, Scroll Layers, xy](../../evidence/stack2-xy-3.png) |

The center in native XYZ is (4708, 3891, 12385). Source row 99, column 269 on w058. Ray hits in column order out of 279,552 are 279,552 / 279,552 / 279,552 / 279,552.

## 3. PHerc. 1447, w060, Z 11320

Local M7 leads geometrically in this crop. Some central fibers are shared across the views, while the horizontal bands near the bottom disagree.

| Published | VC3D out | Local M7 | Scroll Layers |
|:---:|:---:|:---:|:---:|
| ![Window 3, Published, surface](../../evidence/stack3-surface-0.png) | ![Window 3, VC3D out, surface](../../evidence/stack3-surface-1.png) | ![Window 3, Local M7, surface](../../evidence/stack3-surface-2.png) | ![Window 3, Scroll Layers, surface](../../evidence/stack3-surface-3.png) |
| ![Window 3, Published, xy](../../evidence/stack3-xy-0.png) | ![Window 3, VC3D out, xy](../../evidence/stack3-xy-1.png) | ![Window 3, Local M7, xy](../../evidence/stack3-xy-2.png) | ![Window 3, Scroll Layers, xy](../../evidence/stack3-xy-3.png) |

The center in native XYZ is (3352, 4445, 11320). Source row 25, column 337 on w058. Ray hits in column order out of 279,552 are 279,040 / 279,040 / 279,040 / 271,872.

## 4. PHerc. 139, w025, Z 4779

The central vertical fibers reappear on the proposal. Look for an abrupt change of depth just below the center, also visible on the green line.

| Published | VC3D in | Local M7 | Scroll Layers |
|:---:|:---:|:---:|:---:|
| ![Window 4, Published, surface](../../evidence/stack4-surface-0.png) | ![Window 4, VC3D in, surface](../../evidence/stack4-surface-1.png) | ![Window 4, Local M7, surface](../../evidence/stack4-surface-2.png) | ![Window 4, Scroll Layers, surface](../../evidence/stack4-surface-3.png) |
| ![Window 4, Published, xy](../../evidence/stack4-xy-0.png) | ![Window 4, VC3D in, xy](../../evidence/stack4-xy-1.png) | ![Window 4, Local M7, xy](../../evidence/stack4-xy-2.png) | ![Window 4, Scroll Layers, xy](../../evidence/stack4-xy-3.png) |

The center in native XYZ is (3440, 3926, 4779). Source row 161, column 191 on w023. Ray hits in column order out of 279,552 are 279,552 / 279,552 / 279,552 / 274,944.

## 5. PHerc. 139, w042, Z 3142

This is a loss in the weakest interval for the assumed count. The proposal shows a parallel strip with texture different from the reference.

| Published | VC3D out | Local M7 | Scroll Layers |
|:---:|:---:|:---:|:---:|
| ![Window 5, Published, surface](../../evidence/stack5-surface-0.png) | ![Window 5, VC3D out, surface](../../evidence/stack5-surface-1.png) | ![Window 5, Local M7, surface](../../evidence/stack5-surface-2.png) | ![Window 5, Scroll Layers, surface](../../evidence/stack5-surface-3.png) |
| ![Window 5, Published, xy](../../evidence/stack5-xy-0.png) | ![Window 5, VC3D out, xy](../../evidence/stack5-xy-1.png) | ![Window 5, Local M7, xy](../../evidence/stack5-xy-2.png) | ![Window 5, Scroll Layers, xy](../../evidence/stack5-xy-3.png) |

The center in native XYZ is (2212, 2852, 3142). Source row 34, column 340 on w040. Ray hits in column order out of 279,552 are 278,038 / 277,607 / 278,528 / 278,528.

## 6. PHerc. 139, w057, Z 5007

The transverse bands and fine vertical texture match across much of the image. A small angular artifact remains near the bottom right.

| Published | VC3D in | Local M7 | Scroll Layers |
|:---:|:---:|:---:|:---:|
| ![Window 6, Published, surface](../../evidence/stack6-surface-0.png) | ![Window 6, VC3D in, surface](../../evidence/stack6-surface-1.png) | ![Window 6, Local M7, surface](../../evidence/stack6-surface-2.png) | ![Window 6, Scroll Layers, surface](../../evidence/stack6-surface-3.png) |
| ![Window 6, Published, xy](../../evidence/stack6-xy-0.png) | ![Window 6, VC3D in, xy](../../evidence/stack6-xy-1.png) | ![Window 6, Local M7, xy](../../evidence/stack6-xy-2.png) | ![Window 6, Scroll Layers, xy](../../evidence/stack6-xy-3.png) |

The center in native XYZ is (2854, 2249, 5007). Source row 174, column 236 on w055. Ray hits in column order out of 279,552 are 279,552 / 279,552 / 279,552 / 279,552.

## Reproduction

Build the distance library and run the [three-layer test with controls](README.md). For panels 1–3, use the same `proposed` and `native` directories.

```bash
python3 -m pip install Pillow
for i in 1 2 3
do
  python3 -m recto.stack.panels "$i" proposed native images --fetch cache
done
```

For panels 4, 5 and 6 use the PHerc. 139 outputs for 23–27, 40–44 and 55–59, respectively. [Rendering code](panels.py) · [License and credits](../../DATA_SOURCES.md)
