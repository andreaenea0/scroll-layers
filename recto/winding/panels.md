# Native CT at eight locations

[Read the full measurements](results.md) · [Run the tool](README.md) · [CT and mesh credits](../../DATA_SOURCES.md)

At each location, compare the fiber pattern across the first row. The second row shows where each mesh cuts the **same XY slice** at the center of the window. Cyan marks the published grid, amber the VC3D control and green the Scroll Layers proposal. The cyan grid at winding 46 has a known duplication problem. At other windings it was withheld from the solver and serves as a reference.

These are selected examples. We chose the locations after inspecting the geometry. A favorable or unfavorable crop need not reflect the whole winding. Two examples include the directions where VC3D won on the whole target.

Each top image shows 32 × 20 grid cells sampled at 16 × 16 points per cell, about 6.1 × 3.8 mm with local distortion. The three meshes are sampled on common rays using triangle intersections. Rays extend eight native voxels past each flank. A miss or an incomplete bracket cell is black. Dark CT can also appear black. Each bottom image shows 256 × 160 original pixels at 2× magnification. Every view uses the same intensity limits of 36 and 178. The CT comes from PHerc. 139 scan `20250728140407` at 9.362 µm. There is no texture filling or ink prediction.

## 1 · Proposed interval 45–47 · Z 4788

| Published w046 | VC3D inward from 47 | Scroll Layers |
|:---:|:---:|:---:|
| ![Published surface at window 1](../../evidence/wind1-surface-0.png) | ![VC3D surface at window 1](../../evidence/wind1-surface-1.png) | ![Scroll Layers surface at window 1](../../evidence/wind1-surface-2.png) |
| ![Published section at window 1](../../evidence/wind1-xy-0.png) | ![VC3D section at window 1](../../evidence/wind1-xy-1.png) | ![Scroll Layers section at window 1](../../evidence/wind1-xy-2.png) |

At the center of the XY view, the published trace follows the bright band to the left of the proposed one. The two proposals share several vertical bundles. The long dark interruption in the middle of the VC3D render is smaller in the green trace's render.

Center XYZ (4368, 2881, 4788), inner grid row 111, column 100. 163,840 of 163,840 samples per surface.

## 2 · Proposed interval 45–47 · Z 5357

| Published w046 | VC3D inward from 47 | Scroll Layers |
|:---:|:---:|:---:|
| ![Published surface at window 2](../../evidence/wind2-surface-0.png) | ![VC3D surface at window 2](../../evidence/wind2-surface-1.png) | ![Scroll Layers surface at window 2](../../evidence/wind2-surface-2.png) |
| ![Published section at window 2](../../evidence/wind2-xy-0.png) | ![VC3D section at window 2](../../evidence/wind2-xy-1.png) | ![Scroll Layers section at window 2](../../evidence/wind2-xy-2.png) |

The two reconstructions share bright specks and horizontal fibers toward the right. The published grid samples a different pattern, with a large dark patch at lower right. The two bright bands nearly merge toward the right of the slice.

Center XYZ (3602, 4460, 5357), inner grid row 146, column 200. 161,280 of 163,840 samples per surface.

## 3 · Proposed interval 45–47 · Z 6079

| Published w046 | VC3D inward from 47 | Scroll Layers |
|:---:|:---:|:---:|
| ![Published surface at window 3](../../evidence/wind3-surface-0.png) | ![VC3D surface at window 3](../../evidence/wind3-surface-1.png) | ![Scroll Layers surface at window 3](../../evidence/wind3-surface-2.png) |
| ![Published section at window 3](../../evidence/wind3-xy-0.png) | ![VC3D section at window 3](../../evidence/wind3-xy-1.png) | ![Scroll Layers section at window 3](../../evidence/wind3-xy-2.png) |

The two proposals differ only slightly in the XY view. Both encounter two long dark interruptions in the surface render. In this window the cyan trace sits to their right. A single section cannot establish continuity around the scroll.

Center XYZ (1692, 3987, 6079), inner grid row 175, column 301. 163,840 of 163,840 samples per surface.

## 4 · Removed winding 30 · Z 4357

| Published w030 | VC3D inward from 31 | Scroll Layers |
|:---:|:---:|:---:|
| ![Published surface at window 4](../../evidence/wind4-surface-0.png) | ![VC3D surface at window 4](../../evidence/wind4-surface-1.png) | ![Scroll Layers surface at window 4](../../evidence/wind4-surface-2.png) |
| ![Published section at window 4](../../evidence/wind4-xy-0.png) | ![VC3D section at window 4](../../evidence/wind4-xy-1.png) | ![Scroll Layers section at window 4](../../evidence/wind4-xy-2.png) |

The reference and proposed surface share horizontal striations and the small bright flecks near the upper right. VC3D departs toward the upper band. The dark area below the central crossing remains larger than in the reference even with both flanks.

Center XYZ (2543, 2839, 4357), inner grid row 133, column 90. 163,840 of 163,840 samples per surface.

## 5 · Removed winding 56 · Z 5284

| Published w056 | VC3D inward from 57 | Scroll Layers |
|:---:|:---:|:---:|
| ![Published surface at window 5](../../evidence/wind5-surface-0.png) | ![VC3D surface at window 5](../../evidence/wind5-surface-1.png) | ![Scroll Layers surface at window 5](../../evidence/wind5-surface-2.png) |
| ![Published section at window 5](../../evidence/wind5-xy-0.png) | ![VC3D section at window 5](../../evidence/wind5-xy-1.png) | ![Scroll Layers section at window 5](../../evidence/wind5-xy-2.png) |

The proposed trace and reference both follow a small bend near the middle of the slice. Compare the diagonal fiber bundle at lower left. Black rectangular gaps are missing bracket cells shared by all three views.

Center XYZ (3231, 2284, 5284), inner grid row 188, column 254. 144,896 of 163,840 samples per surface.

## 6 · Removed winding 34 · Z 5098

| Published w034 | VC3D outward from 33 | Scroll Layers |
|:---:|:---:|:---:|
| ![Published surface at window 6](../../evidence/wind6-surface-0.png) | ![VC3D surface at window 6](../../evidence/wind6-surface-1.png) | ![Scroll Layers surface at window 6](../../evidence/wind6-surface-2.png) |
| ![Published section at window 6](../../evidence/wind6-xy-0.png) | ![VC3D section at window 6](../../evidence/wind6-xy-1.png) | ![Scroll Layers section at window 6](../../evidence/wind6-xy-2.png) |

Outward VC3D wins on this winding as a whole (33.41% versus 25.63%). All three traces run close to a narrow fold. Both reconstructions show large dark areas absent from the reference. The bend at the center warrants manual tracing.

Center XYZ (4279, 3288, 5098), inner grid row 172, column 186. 162,816 of 163,840 samples per surface.

## 7 · Removed winding 36 · Z 5489

| Published w036 | VC3D inward from 37 | Scroll Layers |
|:---:|:---:|:---:|
| ![Published surface at window 7](../../evidence/wind7-surface-0.png) | ![VC3D surface at window 7](../../evidence/wind7-surface-1.png) | ![Scroll Layers surface at window 7](../../evidence/wind7-surface-2.png) |
| ![Published section at window 7](../../evidence/wind7-xy-0.png) | ![VC3D section at window 7](../../evidence/wind7-xy-1.png) | ![Scroll Layers section at window 7](../../evidence/wind7-xy-2.png) |

Inward VC3D wins on this winding as a whole (42.62% versus 37.87%). The central lines in this one plane look similar, yet neither surface reproduces all of the texture on the right. The block at bottom center is outside the common bracket.

Center XYZ (4130, 3964, 5489), inner grid row 142, column 128. 137,984 of 163,840 samples per surface.

## 8 · Removed winding 24 · Z 4956

| Published w024 | VC3D inward from 25 | Scroll Layers |
|:---:|:---:|:---:|
| ![Published surface at window 8](../../evidence/wind8-surface-0.png) | ![VC3D surface at window 8](../../evidence/wind8-surface-1.png) | ![Scroll Layers surface at window 8](../../evidence/wind8-surface-2.png) |
| ![Published section at window 8](../../evidence/wind8-xy-0.png) | ![VC3D section at window 8](../../evidence/wind8-xy-1.png) | ![Scroll Layers section at window 8](../../evidence/wind8-xy-2.png) |

The reference and proposal show a bright central band with roughly horizontal fibers. The VC3D surface has a wider interruption toward the lower right. In the slice a bright ridge splits just above the center, leaving more than one plausible path.

Center XYZ (3986, 3480, 4956), inner grid row 168, column 155. 151,296 of 163,840 samples per surface.

## Reproduce the views

After the [geometry and VC3D runs](results.md#reproduce-the-checks), compile `crossing.cpp` as described there and run the following command at the repository root. Add `--ids 1 4` to generate only those windows.

```bash
python3 -m recto.winding.panels proposal compared native figures --fetch cache
```

[Rendering code](panels.py) · [Plane and triangle intersection code](crossing.cpp)
