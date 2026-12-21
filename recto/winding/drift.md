# A CT correction that keeps the original TIFXYZ mask

[Try the code](drift.py) · [Common test](drift_test.py) · [Per-reference counts for PHerc. 139](drift-139.json) · [PHerc. 1447](drift-1447.json) · [Changes and reader scores](drift-results.json) · [Terms and attribution](../../DATA_SOURCES.md)

Use this to inspect fibers near a specific face. **Keep the original grid for comparison and for ink sampling.** On two scrolls the correction improves agreement with ATLAS-15k and weakens agreement with the numbered surfaces. On 15 labeled PHerc. 139 windows it also reduces average precision for Reader V4.

## Try one segment

Run from the repository root with Python 3.10+, Linux and a C++17 compiler. The [Interleaf example](../stack/refit.md#recreate-one-input-from-public-data) downloads public CT and creates a test input from the author's archive. The second command accepts any compatible TIFXYZ and local uint8 CT in ZYX order. The third uses the same public acquisition online.

```sh
python3 -m pip install -r recto/flow/requirements.txt requests pyarrow imagecodecs pillow
python3 -m recto.stack.refit_test Interleaf-Meshes.zip example --example --fetch cache
python3 -m recto.winding.drift example/start.tifxyz review --build --axis 3100 3450 \
  --npy example/ct.npy --origin 3840 2304 3072
python3 -m recto.winding.drift example/start.tifxyz streamed --axis 3100 3450 --scroll 139 --fetch cache
```

Open `review/drift.tifxyz` in VC3D against PHerc. 139 acquisition `20250728140407`. Compare near XYZ (4066, 2461, 3261). Both runs retained all 1,491 valid vertices. Our float32 XYZ arrays gave SHA-256 `59d8e360b6c43bbbdbf1180a1e0a120bb518d090c94842b3591bbf6273746676`. The output is a new grid and a JSON receipt. Original files stay intact. The XYZ coordinates encode holes as −1. Other channels or custom annotations on the input are not copied.

The sign matters. Use a known scroll axis in native XY for a consistently wound grid, or omit `--axis` to take the column tangent crossed with the row tangent. Use `--flip` to reverse that choice. A single sign may be inappropriate for a folded segment. Supply `--volume-id` for a local grid lacking the acquisition ID. Online mode requests a rectangular CT crop around the input with a default decoded limit of 3 GB. For long grids use a local memory-mapped CT or crop the segment first. Vertices outside the CT support keep their original coordinates.

## What changes

The [kernel](drift.cpp) samples 23 trilinear CT intensities along a masked normal at each vertex. The normal comes from a grid smoothed at σ 1.1 cells. We blur the depth profile at σ 0.95 voxels and apply the [asymmetric ridge score](../stack/ridge.py) at half-voxel intervals. We fit the peak locally, smooth shifts over measured neighbors at σ 0.95 cells, then limit normal displacement to four native voxels.

The code checks the two triangles of each complete cell against their original orientation and area. It reduces motion at unstable cells and tapers the reduction around them. Persistent failures trigger a restart from the input, accepting each move only if all incident complete cells pass. Original defects may remain unchanged. The procedure checks local deformations. It cannot certify the same sheet at a contact or prevent a crossing with another grid.

## Results on four sets of input grids

We developed this correction on familiar data after seeing the raw comparisons. We applied the same code and settings to each tool’s exports. For PHerc. 139 we use the fixed axis (3100, 3450). For PHerc. 1447 we use the [moving axis](drift_test.py) from the earlier test. None of the four runs added or removed valid vertices. Together they contain 53,709,307 valid vertices.

The score is the fraction of a reference reached by **one** exported grid within two native voxels. We choose the best grid on each reference separately before and after correction. Each reference has the same weight. Missing hits count as failures.

| Input | Grids | ATLAS before → after | Improved patches | Registered before → after |
|---|---:|---:|---:|---:|
| PHerc. 139 [Sweep](sweep-results.md) | 394 | 69.87% → 81.47% | 71/75 | 49.11% → 43.87% |
| PHerc. 139 [HerculeX Trace](contact.md#reproduce) | 329 | 71.28% → 84.39% | 73/75 | 56.47% → 54.58% |
| PHerc. 1447 [Fan](fan-results.md) | 80 | 52.49% → 59.50% | 16/16 | 31.24% → 27.83% |
| PHerc. 1447 [HoloLock 0.5.1](fan-plan.md) | 80 | 37.24% → 40.33% | 16/16 | 28.02% → 24.84% |

These are 176 gains in 182 paired comparisons on **91 distinct ATLAS patches**, each used twice. Patches can overlap. The registered comparison uses 37 surfaces on PHerc. 139 and three on PHerc. 1447. The two sets of references need not mark the same depth in a sheet.

[Generate the XY sections and side-by-side CT views](sweep-panels.md#reproduce-the-comparisons) for the two largest wins, two largest losses and the median patch. The [PHerc. 1447 comparison](fan-panels.md) shows the earlier refit procedure on a separate volume.

**Ambiguity increases.** Among 981,392 ATLAS positions on PHerc. 139, the number with multiple intersections differing by more than 0.05 voxel within four voxels rises from 246 to 7,741 for Sweep and 1,477 to 6,149 for Trace. On PHerc. 1447 the corresponding counts among 668,363 positions rise from 106 to 823 for Fan and from 89 to 312 for HoloLock. These can be different layers or overlapping estimates.

## Does this also help Reader V4?

On the [same 30 known PHerc. 139 sites](chart-reader-plan.md) we accepted the same 15 landmarks. We applied the correction on each native 384 × 384 sample grid. For the primary arm we recomputed normals and aligned them with the original directions. We also kept the original directions as a control. Masks and supervision were identical. The inputs have 1,221,192 supervised pixels including 515,212 marked as ink. All variants support 1,018,080. Missing pixels rank below every prediction.

| Sampled geometry | Mean AP | Mean AUROC | AP wins vs original |
|---|---:|---:|---:|
| Original multi-turn chart | 60.91% | 58.97% | – |
| Corrected, new normals | 52.97% | 54.92% | 3/15 |
| Corrected, original normals | 52.31% | 54.71% | 2/15 |

The correction fails our test of a higher mean and wins on at least eight sites. We use the fixed public weights on previously annotated areas. No training or new text is involved. The [scorer](drift_reader.py) saves numerical summaries only.

## Reproduce the benchmark

Start with the [matched PHerc. 139 run](sweep-plan.md#reproduce) including the triangle intersection library, the [PHerc. 1447 comparison](fan-plan.md) and their data dependencies. Here `TRACE` is the 329-grid pilot, `proposals` the 80-grid Fan output and `HOLO` the 80 HoloLock grids. Each CT file is downloaded and checked on first use. The PHerc. 139 crop includes a margin around the matched prediction box and needs 2.73 GB of disk. The reports contain per-grid digests, corrected hit counts and the number of vertices where motion was reduced.

```sh
python3 -m unittest recto.winding.test_drift recto.winding.test_sweep recto.winding.test_fan
python3 -m recto.winding.drift_test sweep matched sweep-fit.json --build --ct ct139.npy --fetch cache --atlas atlas
python3 -m recto.winding.drift_test trace TRACE trace-fit.json --ct ct139.npy --fetch cache --atlas atlas
python3 -m recto.winding.drift_test fan proposals fan-fit.json --ct ct1447.npy --fetch cache --atlas atlas
python3 -m recto.winding.drift_test holo HOLO holo-fit.json --ct ct1447.npy --fetch cache --atlas atlas
```

Use the [Reader V4 setup](chart-reader-plan.md#run) and the extended M7 chart for the ink check.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 -m recto.winding.drift_reader extended/chart.npz drift-ink \
  --build --weights reader-v4.pth --labels datasets --mesh public-bucket --fetch cache
```
