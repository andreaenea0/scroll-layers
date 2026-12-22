# Stop carrying a depth error across a fracture

On the broken lower chart of PHerc. 846B, a single mark in a fixed view now gets **102,756 of 161,812 reference depths within four voxels** (63.50%). The [earlier one-mark method](ribbon-click.md#transfer-result-on-the-sharper-bend) reached 40.98%. We developed the correction after inspecting the earlier failure. This does not change the result of that transfer test.

## What changes in the fit

Profiles taken along a fixed camera ray mix more neighboring material as a sheet bends. Re-sample the stack along each estimated local normal. Estimate how much the selected face moves relative to its neighbors. Fit one field of displacements by weighted least squares. With a transverse fracture, comparing profiles across the gap can displace an entire side of the graph.

The [new solver](ribbon_fault.py) integrates missing CT density along candidate lines in the chart. If it finds a long response extending from a side, it drops the displacement constraints crossing that line. Other stages, including interpolation, still have a smoothness prior across the line. This detector models a **single, approximately straight** fracture. It can miss a branch, or cut a continuous sheet through a dark patch. The scan comes from the same public CT blocks used for the one-mark fit. No M7 or ink prediction is involved.

| View and update | Within 4 | Error ≥9 | Median | 90th percentile |
|---|---:|---:|---:|---:|
| Lower, original one-click transport | 40.98% | 46.82% | 7.32 | 71.15 |
| Lower, moving normals only | 46.58% | 39.94% | 4.82 | 40.32 |
| Lower, moving normals and cut | **63.50%** | **19.62%** | **2.48** | **14.72** |
| Upper, original one-click transport | 77.02% | **5.80%** | 1.83 | **6.98** |
| Upper, moving normals only | 77.07% | 6.77% | 1.75 | 7.40 |
| Upper, moving normals and detector | 77.07% | 6.77% | 1.75 | 7.40 |

[Full counts and array digests](ribbon-fault.json). These are absolute errors in native voxels along the fixed depth axis, including all folds. The control keeps the normal update identical and disables only the cut. In the lower rectangle the cut added **27,384** correct depths compared with this control. Compared with the initial graph the full procedure gained 41,246 positions and lost 4,804. Far from the mark line, 74,658 of 117,480 were within four. In the upper rectangle no fracture was detected. Both new outputs matched byte for byte and had more large errors than the initial fit.

The **worst error still exceeds 540 voxels**. Two branches can appear at the same chart position. A single-valued graph cannot follow both. The numerical fit covers the entire rectangle. The `review.npy` array flags the proposed seam for inspection. Masking the 1,078 flagged grid vertices and counting every unsupported reference position as a miss leaves 102,354 / 161,812 within four. This is a geometric result. A seam mask says nothing about the identity or presence of ink.

## Reproduce

Use the [one-mark setup and reference extraction](ribbon-click.md#run). The estimate is made in its own directory before the reference is opened. `before.npy`, `uncut.npy` and `after.npy` are depth fields in the saved camera. The last two are the ablation pair. We reproduced both predictions for each rectangle from the cached public CT and checked array equality.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -m recto.winding.ribbon_fault low-fits ct-cache --lower
python3 -m recto.winding.ribbon_fault_score ref-low low-fits --lower
python3 -m recto.winding.ribbon_fault top-fits ct-cache
python3 -m recto.winding.ribbon_fault_score reference top-fits
```

[Evaluator](ribbon_fault_score.py) · [Data and attribution](ribbon-846b.md). Credit to the Vesuvius Challenge contributors, Angelotti et al. and David de Meij. Derived measurements CC BY-NC 4.0. Original code MIT.
