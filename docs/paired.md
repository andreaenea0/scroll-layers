# Repairing gaps on native surfaces

How often can a second trace or the original CT improve a real VC3D Inpaint result? We removed 16,297 known positions in 141 discs on PHerc0500P2 and PHerc0814. We ran the official 18 December VC3D Linux build on each punctured window with the corresponding M7 volume. The [transfer](transfer.md) and [CT refit](refit.md) solvers then tried to correct the fill. Each method preserves all known positions.

## Correction, 22 December 2026

Our Inpaint runs did not pass `normal_grid_path`. VC3D then drops the normal-grid term without a message, so the volume has no effect on the fill. We ran all 141 gaps again with the published normal grids and changed nothing else. A rerun without grids matched the recorded scores on the 16 gaps checked.

| Same 141 gaps | Pooled error | Median gap | Positions over 4 | Over 8 |
|---|---:|---:|---:|---:|
| Inpaint, no grids (as recorded below) | 5.479 | 4.346 | 7,707 | 3,740 |
| **Inpaint, published grids** | **3.793** | 1.789 | 3,529 | 1,525 |
| Biharmonic interpolation | 2.433 | 1.546 | | |
| Inpaint without grids + combined rule | 3.175 | | 4,163 | 1,856 |
| Profile matching | 1.790 | 1.146 | | |

With grids Inpaint improves 116 gaps and worsens 25. The combined rule beats it on only 78 gaps, profile matching on 119. On PHerc0500P2 a few fills with grids run far from the sheet, with a mean error of up to 35.9 voxels in one gap. We have not found the cause. Every other number on this page starts from Inpaint **without** grids, and the program below still runs it that way. [Every case with grids, the 16 repeats without, the settings and the addresses of the grids](../evidence/revised/paired-grids.json). ChaseHendrick had reported the same silent case for growth in villa [#2080](https://github.com/ScrollPrize/villa/issues/2080).

**The starting fill matters.** The planned correction reduced Inpaint's mean absolute normal error from 5.479 to 3.175 voxels. It improved the mean in 119 gaps, worsened one and left 21 unchanged. A geometry-only baseline reached 2.433 voxels, helped by a strong result on PHerc0500P2. We therefore also ran the same corrections starting from that smoother baseline, in a separate exploratory comparison below.

![First indexed gap in each scan, with surfaces and the corresponding CT intersections](../evidence/paired-first.png)

The first PHerc0500P2 gap also had the largest improvement. In the first row the Inpaint surface leaves the reference through the hole. In the second row, smooth interpolation alone brings the surface to a different depth. Zoom in on the XY views before interpreting texture. These are geometric comparisons against published segmentations. They do not establish which winding is correct.

## Planned comparison

The combined rule takes the donor correction if accepted and otherwise uses strict CT refitting. Each individual correction keeps native Inpaint unchanged if it abstains. The second trace was accepted in 67 gaps, all 67 with lower mean error than Inpaint. The strict CT rule acted on 101, of which 100 improved.

| Method | Mean error | Median | Over 4 | Over 8 | New over 4 | New over 8 | Better / worse / same gaps |
|---|---:|---:|---:|---:|---:|---:|---:|
| VC3D Inpaint, no normal grids | 5.479 | 3.707 | 7,707 | 3,740 | 0 | 0 | 0 / 0 / 141 |
| Biharmonic | 2.433 | 1.221 | 2,973 | 1,058 | 1,209 | 753 | 128 / 13 / 0 |
| Inpaint + CT | 3.854 | 1.901 | 5,003 | 2,340 | 140 | 27 | 100 / 1 / 40 |
| Inpaint + second trace | 3.883 | 2.069 | 5,501 | 2,432 | 14 | 5 | 67 / 0 / 74 |
| Inpaint + combined rule | **3.175** | 1.303 | 4,163 | 1,856 | 135 | 30 | 119 / 1 / 21 |

Columns headed “new” count positions passing the threshold with native Inpaint without grids but failing it with the indicated method. The smoother baseline has a lower pooled mean than the combined rule, yet introduces 753 new errors over eight voxels against 30. The two objectives favor different choices. All values include abstentions. Error is the absolute component along the published surface normal, in native voxels, at the same chart position. It ignores tangential shifts and can miss a sheet switch. All means pool positions, giving larger holes more weight.

| Group | Gaps | Positions | Inpaint, no grids | Biharmonic | CT | Second trace | Combined |
|---|---:|---:|---:|---:|---:|---:|---:|
| PHerc0500P2 | 109 | 12,233 | 6.123 | 2.018 | 4.599 | 4.277 | 3.786 |
| PHerc0814 | 32 | 4,064 | 3.540 | 3.681 | 1.613 | 2.695 | 1.335 |
| Radius 3 | 44 | 1,276 | 3.206 | 1.016 | 2.339 | 1.850 | 1.504 |
| Radius 6 | 68 | 7,684 | 5.444 | 1.893 | 3.959 | 3.941 | 3.206 |
| Radius 9 | 29 | 7,337 | 5.911 | 3.244 | 4.008 | 4.175 | 3.432 |

We resampled the nine groups linked through shared traces 10,000 times. The exploratory 95% interval for the pooled change from Inpaint to combined was −2.696 to −1.881 voxels. Only two scans contribute, some traces were produced by related methods, and different traces may share systematic errors. This interval describes the sampled collection. See [measurements and decisions](../evidence/revised/paired-native.json).

![Largest improvement and largest regression, including the smooth control](../evidence/paired-extremes.png)

The only gap with worse mean error was PHerc0500P2-20250611171745-1. There was a long gap in the donor, so CT made the update. The mean rose from 2.826 to 3.083, while the smooth estimate reached 0.914. The worst individual position in the full combined run was still 42.72 voxels away along the normal.

## Exploratory rerun from geometry

After seeing the preceding scores we tried a different starting surface, keeping the masks and numerical correction methods fixed. The seed minimizes the squared five-point Laplacian including equations on the known rim. Its geometry matched all 141 biharmonic controls. The following counts are relative to that seed. This comparison reuses the same cases and needs validation on new surfaces.

| Starting from biharmonic | PHerc0500P2 | PHerc0814 | Pooled | Over 4 | Over 8 | New over 8 | Better / worse / same gaps |
|---|---:|---:|---:|---:|---:|---:|---:|
| Unchanged | 2.018 | 3.681 | 2.433 | 2,973 | 1,058 | 0 | 0 / 0 / 141 |
| Strict CT | 1.704 | 1.786 | 1.724 | 1,849 | 482 | 66 | 81 / 24 / 36 |
| Compact CT | 1.661 | 1.355 | 1.585 | 1,603 | 348 | 89 | 83 / 29 / 29 |
| Second trace | 1.330 | 2.822 | 1.702 | 1,987 | 712 | 13 | 68 / 1 / 72 |
| Second trace, otherwise strict CT | 1.370 | 1.513 | **1.406** | 1,556 | 443 | 75 | 105 / 20 / 16 |

The lower pooled mean came with 20 regressions. On PHerc0814 both the compact correction and the planned Inpaint combination gave lower means than the combination from geometry. The compact screen allows some enclosed zeros in CT. Inspect the [case-level results](../evidence/revised/paired-seed.json) before choosing. This experiment supplies a provisional fill everywhere. Direct repair of an empty gap is deliberately more restrictive.

## Existing holes, with no artificial masks

We also ran [direct transfer without a fill](transfer.md) on the 30 unmodified source charts with their paired donors. Across 1,017 enclosed components it proposed 85 repairs, adding 493 vertices and 970 complete faces. Of these repairs 83 were on PHerc0500P2 and two on PHerc0814. The four PHerc0009B source charts had no enclosed holes. All 1,065,051 valid positions in the directed source inputs were preserved. These counts include related surfaces and possibly the same physical area more than once. There is no withheld answer for these actual holes. A real tear or adjacent sheet can make a proposed repair inappropriate. [Decisions and repair locations](../evidence/revised/paired-natural.json).

## Selection and checks

We took candidate pairs from the [19 December ghostkit audit by EconLearn](https://github.com/EconLearn/ghostkit/blob/main/audit/AUDIT.md). The [manifest](../bench/paired-inputs.json) identifies the 35 public meshes, 30 ordered pairs and exact input digests. The selection favors overlap by design. We used the original pitch-20 versions, which can differ from T2 versions, and excluded the explicit copy. We did not find matching level-zero M7 predictions for the PHerc0009B acquisition in this set.

On the other two scans, the [placement script](../bench/paired_inputs.py) checks room for a complete window, excludes two pilot rectangles on their source charts and skips torn reference cells near the mask. It uses a fixed hash order and no score, CT or donor support to place the discs. The resulting 23 source traces have between one and eight windows. Each selected hole is removed from its chart in every role before any predictions. Other traces can still observe the same physical location. No target vertex had a surviving donor vertex within 0.01 voxel. The references come from published geometry and some include earlier fills.

The [internal plan](../evidence/paired-plan.json) records the inputs, scoring rule and source hashes. A single native call exceeded the original 180-second allowance. The [pre-score note](../evidence/paired-runtime.json) records the local M7 retry and the one timeout change. All 141 predictions were saved and checked before scoring. A fresh run using the published M7 URLs and 710-second allowance reproduced **all 705 arrays exactly**, including the retry. These are internal records and the cohort was known to us.

## Reproduce

From the repository root, verify the recorded output digests and numerical sources offline with `python -m bench.paired_verify`. The [data credits](../DATA_SOURCES.md) identify all inputs. For full replay install the optional VC3D and figure dependencies. Use the official Linux x86-64 `VC3D-728f25b-2026-12-18-linux-x86_64.AppImage` from [Villa releases](https://github.com/ScrollPrize/villa/releases) and verify SHA-256 `c1d48d6e8c8ce1e95960c402e84526fee4328cd269bf678673cdb67ef02c0267` before extracting it with `--appimage-extract`. The latest tag moves. The launcher and native executable are checked before use.

```bash
python -m pip install -e '.[vc3d,benchmark]'
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
export APP=/path/to/squashfs-root/AppRun
python -m bench.paired_inputs --cache cache/pairs --fetch --out output/paired
python -m bench.paired_trial predict --out output/paired --ct cache --fetch --apprun "$APP"
python -m bench.paired_verify --out output/paired --cache cache/pairs
python -m bench.paired_trial score --out output/paired --cache cache/pairs
python -m bench.paired_panels --study output/paired --cache cache/pairs --ct-cache cache \
  --fetch --out output/first.png
python -m bench.paired_panels --study output/paired --cache cache/pairs --ct-cache cache \
  --fetch --extremes --out output/extremes.png
python -m bench.paired_seed predict --study output/paired --cache cache/pairs --ct cache \
  --fetch --out output/seeds
python -m bench.paired_seed score --study output/paired --cache cache/pairs --ct cache \
  --out output/seeds
python -m bench.paired_natural --cache cache/pairs --out output/natural.json
```

Preparation downloads about 46 MiB of meshes. Prediction downloads additional CT blocks and M7 data. Keep the two separate. A local M7 root with `PHerc0500P2.zarr` and `PHerc0814.zarr` can be passed via `--m7`. Rerunning the same prediction command checks and skips complete cases. Use a fresh directory for each comparison. The verification step compares every array digest to our saved run. Floating point libraries can affect exact reproduction. Report any mismatch separately before comparing the numerical scores.

### Reader versions

The original run used the [reader at 2844557](https://github.com/andreaenea0/scroll-layers/blob/28445579cf4906aef06126493287b952eacad57d/scroll_layers/tifxyz.py). The [VC3D compatibility change](https://github.com/andreaenea0/scroll-layers/commit/eb2b4d3cbfd95fe9342bbc0f5209f1eb934f7023) made positive Z mandatory on export and excluded zero-Z vertices on import. The verifier checks the original plan and report against each other, pins the revised reader separately and rejects any other change to the recorded sources. The original source and result digests are unchanged.

Run `python -m bench.paired_verify --cache cache/pairs` after input preparation to compare every voxel coordinate against the earlier eligibility rule. Both conventions gave identical positions and masks across all 35 input grids, with 1,792,914 valid vertices and minimum Z of 746.208740234375. The exact blind selection digest was unchanged. For a fresh numerical replay, use a new output directory. The prediction reader checks the version that actually produced each file.
