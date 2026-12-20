# Continue a recto surface from one side

**Already have a trace?** [Review the new part of a VC3D extension](native.md) or [try a small patch](fixtures/README.md). With persistent correction after GrowPatch, the [mean score across 44 PHerc. 139 trials](carry.md) rose from 83.62 to 89.72. In [20 new windows](spatial.md), persistent correction improved 19 and calibration improved 20. Results [vary on coarse grids](field.md#results). A [paired Reader V4 test](reading.md) found similar average precision before and after correction on 24 regions. The standalone solver below grows a new surface directly from the measured edge.

The most difficult part of the [PHerc. 211 extension](https://github.com/nestorvfx/RectoLocalScrollSolvers/tree/54435f432b755469c4214105037507f667dd18f9/benchmark/finetune_pherc0211/cases/pherc0211__1_extension) is a tight turn about halfway across. The reference method scores 48.65/100 over the whole extension. The method here scores **80.73/100**. It follows the curve of the surrounding layers in the CT, then uses their intensity profiles to correct the surface. Both stages run on a CPU.

| Registered reference | Thin plate · 17.01 | Scroll Layers · 80.73 |
|:---:|:---:|:---:|
| ![Reference fibers](../evidence/recto211-surface-0.png) | ![Thin plate diverging through several sheets](../evidence/recto211-surface-1.png) | ![Recovered fibers and residual error near the crack](../evidence/recto211-surface-2.png) |
| ![Reference at Z 4325](../evidence/recto211-xy4325-0.png) | ![Thin plate at Z 4325](../evidence/recto211-xy4325-1.png) | ![Correction at Z 4325](../evidence/recto211-xy4325-2.png) |
| ![Reference at Z 4440](../evidence/recto211-xy4440-0.png) | ![Thin plate at Z 4440](../evidence/recto211-xy4440-1.png) | ![Correction at Z 4440](../evidence/recto211-xy4440-2.png) |

Follow the horizontal fibers down to the branched crack in the first row. The thin plate cuts through several layers. Our trace follows the bend, but the center below the crack is distorted. The middle row shows a visible kink near the break. The lower row follows the same diagonal as the reference for most of the section. These are native XY planes at Z = 4,325 and 4,440. Each line is a mesh intersection. The images use the same CT, gray window and grid bounds. Hatching marks empty cells.

The two standalone examples have higher scores than the published alternatives we found for those cases. **This advantage does not hold throughout PHerc. 139.** On all 28 extensions in the authors' [stratified subset](https://github.com/nestorvfx/RectoLocalScrollSolvers/blob/54435f432b755469c4214105037507f667dd18f9/docs/results/subset80.txt), the mean score is 68.63 for the corrected output and 81.82 for GrowPatch. [See the case scores and figure recipe](evidence.md).

## Try it

Run from the root of this checkout using Node.js 20 or later. These two examples have no npm packages, compilers or model downloads. Pick a fresh output directory for each run.

```sh
node recto/example.cjs 211 out/211 --fetch
node recto/example.cjs 139 out/139 --fetch
```

The example reads three public coordinate images and at most 360 MiB of native CT for 211, or 200 MiB for 139. It keeps a subsample of the raw volume in memory. It never requests the withheld mesh, a prediction mask or a reference normal.

Each output contains `draft.tifxyz`, `corrected.tifxyz` and `result.json`. Both surfaces include the original measured band. Load the copies into a review project for the corresponding level-zero scan. Toggle them separately and inspect adjacent cross sections around the bend before keeping a continuation. The draft can be better. A continuous front can latch onto a neighboring layer.

## Start from a traced edge

Use an approved band from either scan. The [command](extend.cjs) accepts a local TIFXYZ. Give the direction **in the coordinate image** and the number of cells to add. For example, try a short step on PHerc. 139. The second command replays it from the optional cache.

```sh
node recto/extend.cjs 139 my-band.tifxyz right 20 out/first --fetch ct-cache
node recto/extend.cjs 139 my-band.tifxyz right 20 out/replay --offline ct-cache
```

- The two volume IDs are pinned in [cases.json](cases.json). Select `139` or `211` and use native level-zero XYZ. Each step corresponds to about 47.46 µm. Use `right`, `down`, `left` or `up` to choose an edge. Start with 10–40 steps.
- Export **only approved points**. The command treats every positive XYZ triple as measured. Set all three values to −1 elsewhere. Supply one continuous band at least five vertices wide with at least five shared rows of depth. A ragged boundary is fine. Holes, separated strips and separate validity masks are unsupported.
- Use little-endian uncompressed float32 TIFF strips named `x.tif`, `y.tif` and `z.tif`. Set `scale` in `meta.json` to match the actual grid pitch near 5.07 voxels. Resample a coarser mesh first. Changing only the metadata would give the wrong step.
- The command adds empty rows or columns when needed. The `shift` in `result.json` gives the original grid's upper-left corner in the new frame as column and row. Both outputs preserve approved XYZ positions. A fresh directory is required. Review on the original scan before importing changes.
- `--fetch` reads only the needed level-zero CT blocks from the public S3 dataset. Their addresses disclose the approximate location being traced to the server. Each block takes 2 MiB on disk. Leave out the cache directory to keep only the subsampled intensities in memory. Use `--offline` with an existing cache to disable network access.

For a ready-made input, use the public `sheet.tifxyz` in the [1.9 mm example](https://github.com/nestorvfx/RectoLocalScrollSolvers/tree/54435f432b755469c4214105037507f667dd18f9/examples/extension_1.9mm) and run `139` with `right 40`. Both output coordinate digests match the fixed example above. The [tiled sampler](grid.cjs) reads 31 of the 100 blocks in that example's bounding box and 70 of 180 on the 211 input with `down 80`. Run `node recto/test.cjs` for offline checks on the direction transforms and block boundaries.

## Refit a provisional extension

If you already have a surface, start here. [refit.cjs](refit.cjs) adjusts a provisional band on its own normals. It holds every approved vertex fixed. The refit uses the CT and the two surfaces. A separate copy of the M7 volume, prediction model or normal grids is unnecessary for this step.

```sh
node recto/refit.cjs 139 known.tifxyz grow/surface right 40 out/refit --fetch ct-cache
```

The example arguments are for a 40-cell extension to the right of a traced band. Use the same input conventions as [edge growth](#start-from-a-traced-edge). The first directory contains the approved band only. The second contains that exact band plus the provisional vertices, with no change to the grid dimensions or other cells. For the [upstream GrowPatch command](https://github.com/nestorvfx/RectoLocalScrollSolvers/blob/54435f432b755469c4214105037507f667dd18f9/docs/GUIDE.md), use its `surface` directory on the original fine grid. Its `growpatch` directory uses a coarser native grid and will not align.

The new surface is `refined.tifxyz`. The report lists median, 95th percentile and maximum displacement. These measure movement, not accuracy. Inspect the result in native CT before accepting it. Large shifts can cross into an adjacent sheet.

To try the same operation on a draft from this repository, first run the two fixed examples above. Then use the measured-only `sheet.tifxyz` in each upstream example.

```sh
RECTO=/absolute/path/to/RectoLocalScrollSolvers
node recto/refit.cjs 139 "$RECTO/examples/extension_1.9mm/sheet.tifxyz" \
  out/139/draft.tifxyz right 40 out/139-refit --fetch ct-cache
node recto/refit.cjs 211 "$RECTO/benchmark/finetune_pherc0211/cases/pherc0211__1_extension/sheet.tifxyz" \
  out/211/draft.tifxyz down 80 out/211-refit --fetch ct-cache
```

**Development result.** On the PHerc. 139 worked example, a run of the pinned GrowPatch build scored 79.58. We used local M7 blocks for this example and reproduced the 79.58 score with the complete level-zero prediction volume. After refitting, the score was 96.88 using our implementation of the authors' metric. The fraction uncovered or past half a winding fell from 9.25% to 0%. We used this case to develop the correction. The same operation applied to the two Scroll Layers drafts gave 97.32 on 139 and 82.24 on 211. This is a new postprocessing experiment on the same examples. The earlier, preselected results below are unchanged.

**How it works.** The solver follows shifts in the profile of neighboring layers, including material on both sides of the provisional surface. It integrates the shifts around the two-dimensional grid with the measured vertices as boundary conditions. It uses no preferred absolute brightness. A weak quadratic penalty of 0.0006 limits drift, a second-difference penalty of 0.20 limits bending and the maximum displacement is ten voxels. All three passes use the same settings on every patch. Missing anchors, deep tears and long-range registration error can defeat this approach.

**Relative refit alone.** The 96.88 result is unusually strong. Across all 13 short extensions on PHerc. 139 the same refit reduced the share missed or at least half a winding away from 3.72% to 2.64%, but reduced the mean score from 84.60 to 81.77. In the 1.9 mm example above the [upstream evaluator](https://github.com/nestorvfx/RectoLocalScrollSolvers/blob/54435f432b755469c4214105037507f667dd18f9/benchmark/score_surface.py) reported 96.9 for refitted GrowPatch. It also reported 97.3 and 82.2 for the refitted Scroll Layers drafts.

### Calibrate the depth on the approved band

A provisional strip can look smooth yet sit systematically too high or too low in the papyrus. To estimate that offset, append `--calibrate`. For example, with the directory layout from the previous section, use the following command and review the new `refined.tifxyz`.

```sh
node recto/refit.cjs 139 known.tifxyz grow/surface right 40 out/calibrated --fetch ct-cache --calibrate
```

[Calibration](calibrate.cjs) samples the full-resolution scan at 33 positions along each normal. It measures the intensity centroid above 100 with a 2.6-voxel Gaussian window. The last six measured rows (five on a narrow band) set the local depth reference. We combine the deviation of the strip mean (70%) and the deviation of a smoothed neighborhood (30%). This correction fades near the seam and far from known points. We keep 30% of the relative shift from the original refit. Each component is bounded by three voxels. Cache the blocks to reuse the same data in both passes. The report's block count refers to the first pass.

This mode was developed using the 13 short PHerc. 139 extension cases. It is a single fixed rule, including on the longer 7.6 and 15.2 mm extensions. It can sacrifice accuracy on individual examples. On the first GrowPatch trial the calibrated shift recovered less of the large error than the original refit. If the measured band has atypical contrast or contains a tear, check the alignment on both sides before using the proposal.

### Estimate a persistent shift on longer extensions

The first calibrated refit gradually removes its depth estimate with distance. On a long trace, GrowPatch can stay at the same offset for many millimeters. `--carry` allows a shift to persist where two estimates of direction agree. It uses the same inputs and still locks all approved vertices. Use it in place of `--calibrate`.

```sh
node recto/refit.cjs 139 known.tifxyz grow/surface right 160 out/long --fetch ct-cache --carry
```

[The code](calibrate.cjs) compares the CT centroid on the first 24 new columns with the last six approved ones. It also measures the mean correction from relative alignment on those same 24 columns. Where they agree in sign, it takes the smaller of twice the centroid difference and 1.6 times the relative shift, capped at 1.75 voxels. Opposite signs cancel the persistent term. A local change in centroid contributes 55% of its deviation from the strip mean. Both terms fade in over the first 48 grid steps. The combined depth component is still limited to three voxels. A bad first strip can bias a large area. Check far from the seam as well as right next to it.

This option improved 41 of the [44 GrowPatch proposals](carry.md), including all 31 of width 7.6 mm or longer. We used sampled CT profiles and error maps from the 13 short extensions and five 7.6 mm extensions during development. The [earlier comparison](refit.md) uses `--calibrate` throughout. For padded snapshots, masks or coarse tracing grids use the [VC3D workflow](native.md).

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

**Upstream evaluator.** We also ran [the authors' score_surface.py](https://github.com/nestorvfx/RectoLocalScrollSolvers/blob/54435f432b755469c4214105037507f667dd18f9/benchmark/score_surface.py) on the files generated from a clean download. It reported 75.6 and 80.7 on 211, then 96.5 and 94.6 on 139, in draft and corrected order. The corrected medians were 1.161 and 1.314 voxels. This used Node.js 22.22.1, Python 3.12.10 and PyTorch 2.10.0 on CPU.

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

## Solver API and limits

[solver.cjs](solver.cjs) exports `grow(sample, columns, count)`. The first argument is a function of three real coordinates `sample(x,y,z)` returning a trilinearly interpolated intensity in the native 0–255 range. Supply one array of consecutive XYZ triples per column. All arrays start at the same row. Each ends at its own last measured point. The output contains two arrays of columns with only the new positions, starting just beyond those last points. The fixed example checks the original input hashes. Use the edge command above for other TIFXYZ files.

Use at least five columns and a shared band at least five rows deep. The cross product of increasing column and increasing row must point from the darker trough into the brighter sheet. Rotate the grid when changing growth direction. A reflection reverses this sign. The constants assume the fine pitch and contrast above. The tool has no missing-data detector or automatic stopping test. Keep the requested extent short and inspect it.

The first pass estimates a turn from the dominant CT gradient and the local intensity transition. It limits stretching by keeping neighboring vertices near the original pitch. The second pass samples 113 intensity values per vertex. It measures relative shifts between adjacent profiles over successively smaller windows and solves for one normal displacement per vertex. Positions on the approved band stay fixed. Corrections are capped at seven voxels. A whole winding lost earlier in the trace can remain lost.
