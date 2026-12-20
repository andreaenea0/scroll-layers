# Continue a recto surface from one side

The most difficult part of the [PHerc. 211 extension](https://github.com/nestorvfx/RectoLocalScrollSolvers/tree/54435f432b755469c4214105037507f667dd18f9/benchmark/finetune_pherc0211/cases/pherc0211__1_extension) is a tight turn about halfway across. The reference method scores 48.65/100 over the whole extension. The method here scores **80.73/100**. It follows the curve of the surrounding layers in the CT, then uses their intensity profiles to correct the surface. Both stages run on a CPU.

## Try it

Run from the root of this checkout using Node.js 20 or later. These two examples have no npm packages, compilers or model downloads. Pick a fresh output directory for each run.

```sh
node recto/example.cjs 211 out/211 --fetch
node recto/example.cjs 139 out/139 --fetch
```

The example reads three public coordinate images and at most 360 MiB of native CT for 211, or 200 MiB for 139. It keeps a subsample of the raw volume in memory. It never requests the withheld mesh, a prediction mask or a reference normal.

Each output contains `draft.tifxyz`, `corrected.tifxyz` and `result.json`. Both surfaces include the original measured band. Load the copies into a review project for the corresponding level-zero scan. Toggle them separately and inspect adjacent cross sections around the bend before keeping a continuation. The draft can be better. A continuous front can latch onto a neighboring layer.

## Comparison

These are two public cases from [Mihajlo Nestorović's benchmark](https://github.com/nestorvfx/RectoLocalScrollSolvers/tree/54435f432b755469c4214105037507f667dd18f9/docs) at `54435f432b755469c4214105037507f667dd18f9`. The [data credits and terms](../DATA_SOURCES.md) apply. The inputs have a grid pitch of about 5.07 voxels at 9.362 µm per voxel. The extension of 211 uses 2,920 approved positions up to a ragged edge. The extension of 139 uses 1,600 approved positions up to a straight edge.

| Case and method | Score / 100 | Covered | Uncovered or at least half a winding away |
|---|---:|---:|---:|
| PHerc. 211, 3.8 mm, 5,840 targets · thin plate | 17.01 | 27.38% | 78.70% |
| Same · recto local solver RF | 48.65 | 54.08% | 47.12% |
| Same · Scroll Layers draft | 75.64 | 97.65% | 12.86% |
| Same · **Scroll Layers corrected** | **80.73** | 96.51% | 10.26% |
| PHerc. 139 w056, 1.9 mm, 1,600 targets · thin plate | 48.15 | 99.81% | 37.88% |
| Same · SurfNet S5 | 90.79 | 100% | 0.75% |
| Same · Scroll Layers draft | 96.51 | 100% | 0% |
| Same · **Scroll Layers corrected** | **94.57** | 100% | 0% |

RF and S5 are the highest published scores we found for these respective cases in the upstream [211 results](https://github.com/nestorvfx/RectoLocalScrollSolvers/blob/54435f432b755469c4214105037507f667dd18f9/docs/results/finetune_pherc0211/scores_recto.jsonl) and [139 results](https://github.com/nestorvfx/RectoLocalScrollSolvers/blob/54435f432b755469c4214105037507f667dd18f9/docs/results/scores.jsonl). They are the authors' reported values. The methods have different inputs and training histories. For example, S5 uses learned weights. We did not retrain any model. The corrected output was selected as primary before scoring. The draft improves on it by 1.94 points on 139. There is no per-case switch.

**Evaluation.** The current [measurements](measurements.json) use a separate implementation of the upstream [triangle metric](https://github.com/nestorvfx/RectoLocalScrollSolvers/blob/54435f432b755469c4214105037507f667dd18f9/surfnet/eval/score_gpu.py). At each target, find the nearest predicted vertex and the nearest point on its surrounding 4 × 4 quads, split along the upper-left to lower-right diagonal. Coverage requires a tangential residual of at most three voxels. The [score](https://github.com/nestorvfx/RectoLocalScrollSolvers/blob/54435f432b755469c4214105037507f667dd18f9/surfnet/eval/score.py) gives full credit up to two voxels of normal error, then decays linearly to zero at half the winding spacing. Uncovered points get zero. The last column also counts missing coverage, so it cannot identify a physical switch on its own. We reproduced the thin-plate scores to four decimals in both examples. The upstream implementation can differ at near ties in the nearest-node search.

The two inputs were selected because the authors distribute complete cases, including a difficult failure of their own solver. They are public demonstrations. The original cases and earlier baseline scores were known. We tested settings by hiding part of the approved strip on 211, recorded output digests before loading its reference array, and carried the same solver to 139. The change in sampling direction follows the new orientation of the strip. Two cases cannot establish a typical success rate. There is no claim of ink recovery or time saved by a human annotator.

## Reproduce the comparison with the authors' evaluator

After generating the predictions, use the [upstream environment](https://github.com/nestorvfx/RectoLocalScrollSolvers/blob/54435f432b755469c4214105037507f667dd18f9/docs/GUIDE.md). From a checkout of RectoLocalScrollSolvers at the revision above, run these commands, replacing `OUT` with the absolute path to the output root.

```sh
OUT=/absolute/path/to/out
python benchmark/score_surface.py --device cpu \
  --case benchmark/finetune_pherc0211/cases/pherc0211__1_extension \
  "$OUT/211/draft.tifxyz" "$OUT/211/corrected.tifxyz"
python benchmark/score_surface.py --device cpu \
  --case examples/extension_1.9mm \
  "$OUT/139/draft.tifxyz" "$OUT/139/corrected.tifxyz"
```

[Case manifest](cases.json) lists the CT origin, step and shape in XYZ, plus the hashes for the input channels, sampled intensity bytes and both output grids. For the intensity hash, X is the outer axis and Y varies fastest. For a coordinate hash, concatenate the three float32 coordinates per vertex in grid row order, little-endian, with `(-1,-1,-1)` for missing vertices. The UUID of a new output surface may differ. The solver receives only the measured band and the sampled CT.

## Use the solver on a new band

[solver.cjs](solver.cjs) exports `grow(sample, columns, count)`. The first argument is a function of three real coordinates `sample(x,y,z)` returning a trilinearly interpolated intensity in the native 0–255 range. Supply one array of consecutive XYZ triples per column. All arrays start at the same row. Each ends at its own last measured point. The output contains two arrays of columns with only the new positions, starting just beyond those last points. The demo's TIFF adapter is specific to the pinned images.

Use at least five columns and a shared band at least five rows deep. The cross product of increasing column and increasing row must point from the darker trough into the brighter sheet. Rotate the grid when changing growth direction. A reflection reverses this sign. The constants assume the fine pitch and contrast above. The tool has no missing-data detector or automatic stopping test. Keep the requested extent short and inspect it.

The first pass estimates a turn from the dominant CT gradient and the local intensity transition. It limits stretching by keeping neighboring vertices near the original pitch. The second pass samples 113 intensity values per vertex. It measures relative shifts between adjacent profiles over successively smaller windows and solves for one normal displacement per vertex. Positions on the approved band stay fixed. Corrections are capped at seven voxels. A whole winding lost earlier in the trace can remain lost.
