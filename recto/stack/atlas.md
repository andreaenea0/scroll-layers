# Do the unnumbered proposals intersect other public traces?

[Plan before scoring](https://github.com/andreaenea0/scroll-layers/blob/5d274b3d396fc67eb0630553851aaf834f3f592f/recto/stack/atlas-plan.md) · [Raw CT check](checks.md) · [All counts and mesh digests](atlas.json) · [Evaluator](atlas_eval.py)

On PHerc. 1447, external [ATLAS-15k](https://huggingface.co/datasets/Qualzz20/ATLAS-15k/tree/fabd0c5496d5584a5f4c5783ee60d471198e182f) patches provide **6,820 test positions** between the numbered meshes. Our single-sheet review output passed within two voxels of the reference on 2,760 of 3,630 positions between w058 and w060 and 2,018 of 3,190 between w060 and w062. Native one-step growth reached fewer than half on either interval. The local peak method using both flanks won the first comparison by 67 positions and lost the second by 12.

**We missed our criterion for a consistent advantage over local peaks.** These figures test agreement with a second collection of public surfaces. The ATLAS traces may share information with M7. Some cross other sheets. They are unsuitable for assigning winding numbers or counting new area.

## Equal weight per interval

| Method | w058–w060 | w060–w062 | Mean |
|---|---:|---:|---:|
| Midpoint | 46.45% | 24.42% | 35.43% |
| Local peaks | 77.88% | 62.88% | 70.38% |
| Review | 76.03% | 63.26% | 69.65% |
| Supported subset | 73.42% | 60.75% | 67.08% |
| VC3D out | 48.10% | 33.79% | 40.95% |
| VC3D in | 46.67% | 39.72% | 43.19% |

VC3D starts from one supplied mesh per direction. The remaining methods use both boundaries. This is the [single intermediate surface experiment](checks.md), where w060 is available. The [three-sheet test](results.md) withholds w060 and asks a different question.

## Every primary result

| Flanks | Method | Test rays | Crossings | Within 2 | Within 2, % | Within 4 | Median error |
|---|---|---:|---:|---:|---:|---:|---:|
| 58–60 | Midpoint | 3630 | 3630 | 1686 | 46.45% | 2851 | 2.189 |
| 58–60 | Local peaks | 3630 | 3630 | 2827 | 77.88% | 3420 | 1.055 |
| 58–60 | Review | 3630 | 3630 | 2760 | 76.03% | 3415 | 1.119 |
| 58–60 | Supported subset | 3630 | 3461 | 2665 | 73.42% | 3291 | 1.092 |
| 58–60 | VC3D out | 3630 | 3628 | 1746 | 48.10% | 2798 | 2.078 |
| 58–60 | VC3D in | 3630 | 3614 | 1694 | 46.67% | 2753 | 2.163 |
| 60–62 | Midpoint | 3190 | 3189 | 779 | 24.42% | 1581 | 4.032 |
| 60–62 | Local peaks | 3190 | 3189 | 2006 | 62.88% | 2598 | 1.376 |
| 60–62 | Review | 3190 | 3179 | 2018 | 63.26% | 2620 | 1.375 |
| 60–62 | Supported subset | 3190 | 3004 | 1938 | 60.75% | 2498 | 1.331 |
| 60–62 | VC3D out | 3190 | 3153 | 1078 | 33.79% | 1922 | 3.126 |
| 60–62 | VC3D in | 3190 | 3170 | 1267 | 39.72% | 2032 | 2.717 |

The error is absolute depth difference along the same ray, in native voxels. All method misses remain in the denominator of the two- and four-voxel coverage columns. Median errors include available crossings only.

### What changes with the selection?

Eligibility comes entirely from the two input grids and the external patches. Of 1,282 allowed ATLAS patches in the registered volume, 24 and 23 have any intersection in the two intervals. For the main criterion we require a six-voxel margin along the ray from each boundary and absolute normal cosine at least 0.60. We reject conflicts with a spread above three voxels. This leaves 18 contributing patches per interval, covering 5.22% and 4.37% of active input rays. Patch sets may overlap.

| Pair | Selection | Rays | Review within 2 | Local within 2 |
|---|---|---:|---:|---:|
| 58–60 | 4 voxel margin | 4120 | 2962 (71.89%) | 3043 (73.86%) |
| 58–60 | 6 voxel margin | 3630 | 2760 (76.03%) | 2827 (77.88%) |
| 58–60 | 8 voxel margin | 2756 | 2176 (78.96%) | 2205 (80.01%) |
| 58–60 | Components ≥32 | 3536 | 2724 (77.04%) | 2793 (78.99%) |
| 58–60 | Largest component | 540 | 416 (77.04%) | 442 (81.85%) |
| 60–62 | 4 voxel margin | 3668 | 2123 (57.88%) | 2141 (58.37%) |
| 60–62 | 6 voxel margin | 3190 | 2018 (63.26%) | 2006 (62.88%) |
| 60–62 | 8 voxel margin | 2627 | 1749 (66.58%) | 1732 (65.93%) |
| 60–62 | Components ≥32 | 2919 | 1877 (64.30%) | 1857 (63.62%) |
| 60–62 | Largest component | 646 | 452 (69.97%) | 455 (70.43%) |

The component filters use the six-voxel margin and four-neighbor connectivity on the input grid. The local method wins both largest components. For the second pair the choice of margin also changes the ordering. The [full record](atlas.json) contains every method in each subset.

## Secondary check on PHerc. 139

These are development cases. The [w045–w047 candidate](../winding/README.md) intersects the ATLAS traces at 54.72% within two voxels. The [w049–w051 test](../winding/regional.md) looks at the full interval and the selected region. The original global rule would decline the second interval. The table keeps all eligible rays when a method selects only part of the interval.

| Flanks | Method | Test rays | Crossings | Within 2 | Within 2, % | Within 4 | Median error |
|---|---|---:|---:|---:|---:|---:|---:|
| 45–47 | Midpoint | 5026 | 5021 | 1040 | 20.69% | 1961 | 5.349 |
| 45–47 | Local peaks | 5026 | 5021 | 2859 | 56.88% | 3884 | 1.662 |
| 45–47 | Review | 5026 | 5006 | 2750 | 54.72% | 3801 | 1.755 |
| 45–47 | Supported subset | 5026 | 4924 | 2725 | 54.22% | 3765 | 1.740 |
| 49–51 | Midpoint | 3075 | 3075 | 1230 | 40.00% | 2060 | 2.614 |
| 49–51 | Local peaks | 3075 | 3075 | 2281 | 74.18% | 2852 | 1.135 |
| 49–51 | Selected midpoint | 3075 | 3004 | 1201 | 39.06% | 2011 | 2.622 |
| 49–51 | Selected local peaks | 3075 | 3001 | 2227 | 72.42% | 2793 | 1.125 |
| 49–51 | Forced fit | 3075 | 3075 | 2324 | 75.58% | 2880 | 1.085 |
| 49–51 | Selected fit | 3075 | 3012 | 2271 | 73.85% | 2821 | 1.076 |

These PHerc. 139 scores do not exclude overlap with the numbered w046 or w050 meshes. They cannot establish that an alternative surface bridges the same material beyond a public trace. The [separate distance and CT test](../winding/regional_scan.md) tackles overlap for the partial proposal.

## Reproduce from the repository root

Use Python 3.10+ and a C++17 compiler on Linux. The public dataset downloads are substantial. Allow about 1.5 GB for the three PHerc. 1447 reference shards and 2.4 GB more for PHerc. 139, plus space for M7 and the volume cache. Existing files in the ATLAS directory are checked against the [pinned hashes](../../bench/sources.py).

```bash
python3 -m pip install -r recto/flow/requirements.txt
python3 -m pip install pyarrow requests
c++ -O3 -std=c++17 -fPIC -shared recto/stack/atlas.cpp -o recto/stack/atlas.so
c++ -O3 -std=c++17 -fPIC -shared recto/winding/crossing.cpp -o recto/winding/crossing.so
python3 -m recto.stack.atlas_eval 1447 check1447.json --atlas atlas --fetch cache
python3 -m recto.stack.atlas_eval 139 check139.json --atlas atlas --fetch cache
```

For the native columns, generate the four one-step controls with the [VC3D setup](README.md) and a complete local M7 volume. Add `--vc native` to the PHerc. 1447 evaluation command. The first step of an existing longer run can be reused.

```bash
for i in 58 60
do
  python3 -m recto.stack.vc 1447 "$i" out 1 native --apprun /path/to/AppRun --fetch cache --m7 /path/to/surface.zarr
  python3 -m recto.stack.vc 1447 $((i+2)) in 1 native --apprun /path/to/AppRun --fetch cache --m7 /path/to/surface.zarr
done
```

The [native collector](atlas.cpp) uses actual mesh triangles after indexing the rays into 16-voxel bins. A shared edge can return more than one triangle. Only the range of depths matters for eligibility and each ray has a single reference. We report the number of positive and negative triangle hits as diagnostics. Orientation can differ between patch generators. [Data sources and credits](../../DATA_SOURCES.md)
