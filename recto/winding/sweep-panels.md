# PHerc. 139 in common reference coordinates

[Scores](sweep-results.md) · [Rendering code](sweep_views.py) · [Coordinates and output IDs](sweep-views.json) · [Terms and attribution](../../DATA_SOURCES.md)

These five examples are the two largest losses, median and two largest gains for Scroll Layers by the raw two-voxel ATLAS score difference among 75 patches. The corrected results did not influence example selection. The program generates strips showing **ATLAS on the left, Scroll Layers in the center and HerculeX Trace on the right**. The first strip uses raw meshes and the second applies CT correction to the same methods. For each method and version we take the best grid on that reference.

We sample each complete reference cell at four interior locations, keeping those inside the [test region](sweep-plan.md#targets-and-test). Each location uses a 16-voxel normal segment, absolute cosine ≥0.60 and intersection spread ≤0.05 voxel. Unavailable or ambiguous samples stay black. CT values use the same 36–178 window. XY sections pass through the reference point nearest the median row and column of valid samples. These are native CT samples and geometric intersections. They do not establish layer identity.

## Paired regions

Each count is the number of unambiguous supported CT samples out of the eligible interior samples. This is separate from the two-voxel coverage at reference vertices used to rank the examples. The grid IDs and native centers appear in the [numerical record](sweep-views.json).

| ATLAS | XY centered at | Eligible | Sweep | Trace | Corrected Sweep | Corrected Trace |
|---|---|---:|---:|---:|---:|---:|
| 1-580 | 2037, 3276, 5015 | 13013 | 6138 | 9595 | 5890 | 9600 |
| 2-37 | 2755, 4219, 5163 | 11558 | 8206 | 11413 | 8098 | 11403 |
| 2-471 | 3876, 2193, 5066 | 58253 | 56273 | 56218 | 55970 | 56277 |
| 1-691 | 2414, 2301, 5098 | 66028 | 63458 | 43343 | 61994 | 42983 |
| 1-525 | 1817, 3125, 5065 | 54579 | 38577 | 32049 | 38514 | 31512 |

## Reproduce the comparisons

Use the [matched experiment](sweep-plan.md#reproduce) and both [PHerc. 139 correction reports](drift.md#reproduce-the-benchmark).

```sh
python3 -m recto.winding.sweep_views views --ct ct139.npy --fetch cache --atlas atlas \
  --sweep matched matched/sweep-all.json sweep-fit.json \
  --trace TRACE matched/trace-all.json trace-fit.json
```
