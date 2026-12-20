# Correct an Inpaint fill using only its scan

Use `refit` when you have an original TIFXYZ, a provisional fill of the missing positions and the matching CT. The command adjusts the fill along the local surface normal and places a review marker at the largest movement in each changed gap. No second trace or model weights are needed for the correction. The standard Inpaint output used as an input in these tests comes from Villa.

See the [native VC3D comparison](paired.md) for a separate experiment on PHerc0500P2 and PHerc0814. It includes a geometry-only control, all abstentions and the largest regression.

## Start with PHerc0800

From the [installed checkout](../README.md#try-it-on-real-ct), allow a download of the public numerical package and a local cache of CT blocks.

```bash
python -m pip install -e '.[benchmark,zarr,vc3d]'
python -m bench.refit_example --fetch --cache cache/inpaint --out output/correction
```

Open `output/correction/proposal/surface.tifxyz` in the scan listed in `acquisition.txt`. The two input meshes are in `original.tifxyz` and `fill.tifxyz`. In a separate VC3D workspace, import `proposal/inspect.json` and examine the geometry at each marker in adjacent XY sections. Check the transition to the measured rim as well as the center. This small example adjusts 197 positions on segment `20251028220042`.

## Use your own data

```bash
scroll-layers refit --original before.tifxyz --fill inpaint.tifxyz \
    --volume scan.zarr --voxel-um 8.64 --out output/refit
```

Use the actual voxel size in the mesh coordinate frame. Supply uint8 CT as ZYX in a local Zarr array, OME-Zarr group at level zero or `.npy`. Public Vesuvius Zarr URLs require `--cache DIR` and, on a cache miss, `--fetch`. The shape checks cannot establish that the surfaces and the volume are from the same acquisition. Confirm the level, origin and axis order yourself. The solver covers isotropic mesh pitches 16–22 in scan voxels of 8–10 µm. For PHerc.9B the [comparison uses level two](../scroll_layers/refit_cli.py), at 9.604 µm per coordinate unit.

If your Inpaint run also saved `inpaint_support.tif`, you can request a smaller adjustment. Supply that single-channel integer raster on exactly the original mesh grid. Do not pass an image of a prediction, a high-resolution display mask or `inpaint_trust.tif` here.

```bash
scroll-layers refit --original before.tifxyz --fill inpaint.tifxyz \
    --volume scan.zarr --voxel-um 8.64 --out output/weighted \
    --inpaint-support inpaint.tifxyz/inpaint_support.tif
```

Inspect `report.json`. Every originally valid position comes from the original mesh, including positions the upstream fill tool moved. The output retains complete proposals for rejected bounded holes. **An unchanged fill is still unverified.** Partial fills and holes connected to the outside of the mesh are omitted. Check `omitted_fill_positions`. When the command cannot adjust any gap, it exits with status 3 and writes only the report. It never writes to the original surfaces. Extra channels such as upstream support and growth history remain with their original files.

## Four-scan comparison

We used [daskaersan's numerical release](https://github.com/daskaersan/vc-inpaint-trust/releases/tag/v0.1.0). Each test removes known positions and supplies the standard Inpaint reconstruction. Only the surrounding trace, the preliminary geometry and CT enter the primary correction. Every original target remains in the score, including abstentions. Error is the absolute component of the displacement along the original trace normal, in the coordinates of the input scan. This measures a different quantity from the closest-surface distance used in the rim tests.

| Scan | Gaps | Improved / worse | Positions | Mean, Inpaint → refit | Over 4 | Over 8 |
|---|---:|---:|---:|---:|---:|---:|
| PHerc.9B | 160 | 106 / 37 | 24,968 | 2.389 → 2.216 | 3,591 → 3,183 | 1,207 → 1,049 |
| PHerc0139 | 43 | 29 / 10 | 18,963 | 1.576 → 1.324 | 1,741 → 1,185 | 240 → 149 |
| PHerc0800 | 18 | 16 / 2 | 2,530 | 1.739 → 1.538 | 223 → 192 | 77 → 67 |
| PHerc1447 | 21 | 12 / 7 | 2,457 | 0.979 → 0.837 | 7 → 1 | 0 → 0 |
| **Total** | **242** | **163 / 56** | **48,918** | **1.969 → 1.766** | **5,562 → 4,561** | **1,524 → 1,265** |

Strict refitting changed 42,040 positions. Of the original 1,524 errors above eight voxels, 343 dropped below or to that threshold and 84 previously within tolerance crossed it. There were 682 new crossings of four voxels. The largest error, 94.19 voxels, remained. The mean improved on 18 of 19 distinct source traces. Source `20251028220955` went from 1.143 to 1.152. The 27 runs include repeated sources. Resampling whole source traces within each scroll, the descriptive 95% interval for the mean reduction was 0.146–0.263 voxels. The scans themselves are fixed.

The [internal plan](../evidence/refit-plan.json) was recorded after exploring the solver on 24 other PHerc.9B windows. We had seen these input profiles and other methods' outcomes. The cohorts share some source traces. The [full scores](../evidence/revised/refit-pool.json) include the 20 holes on PHerc1447 excluded by the original authors for alignment. Their mean fell from 3.235 to 2.786, with 303 errors over eight voxels remaining. Keep that trace separate. The two observation screens together used 268 CPU seconds on the main cohort, including local CT handling. Download and human review times will vary.

### Matched surface and XY views

![First preselected gap on each of four public scans](../evidence/refit-first.png)

The first mask in the first eligible run on each scan was selected in advance. The PHerc0139 example is an abstention and the PHerc1447 example has a small regression. The following pair shows the largest improvement and largest regression, as measured by mean error per gap. The outer portions of an image can also include changes in other nearby holes.

![Best and worst strict refit by per-hole mean error](../evidence/refit-extremes.png)

### Prior confidence and the cost of moving points

The [vc-inpaint-trust](https://github.com/daskaersan/vc-inpaint-trust) procedure assigns confidence and veto flags. Our method changes geometry. We used the released flags to stratify the **same input positions** before and after refitting. They are not updated trust judgments for the new mesh. On the 33,127 positions with Inpaint support code 1, errors above eight voxels changed from 278 to 184. On the 19,855 flagged as trusted by vc-inpaint-trust, they changed from 12 to 6. Of 84 new severe errors in the whole cohort, 79 occurred in the upstream “do not read” stratum. Keep that warning.

We developed [support weighting](../evidence/revised/balance-pool.json) after seeing these scores. It retains half the displacement at Inpaint support code 1 or unknown code 0, increasing to 80% over three grid steps in the other parts of the gap. It then checks geometry, CT support and collisions again. It abstains on more components. The optional compact screen is a separate choice that accepts some small enclosed zero clusters as clipped CT values. Strict support is the default.

| Method on the 242 gaps | Mean error | Improved / worse / unchanged | Over 4 | New over 4 | Over 8 | New over 8 |
|---|---:|---:|---:|---:|---:|---:|
| Inpaint | 1.969 | — | 5,562 | — | 1,524 | — |
| Strict CT | 1.766 | 163 / 56 / 23 | 4,561 | 682 | 1,265 | 84 |
| Compact CT | 1.756 | 162 / 57 / 23 | 4,528 | 753 | 1,255 | 92 |
| Strict CT with support weighting | 1.843 | 158 / 28 / 56 | 4,993 | 221 | 1,377 | 36 |

### A separate example on PHerc0814

We fixed the [two procedures](../evidence/refit-fifth-plan.json) before applying them to the published example on trace `20250925161630`. The upstream vc-inpaint-trust model used PHerc0814 during development. Our adjustment uses no output of that model. On the 20 punched holes, the original Inpaint mean was already low. The unweighted method increased the mean and nearly doubled the number of large errors. The [full results](../evidence/revised/refit-fifth.json) include all 8,820 withheld positions.

| Method | Mean | Above 4 | Above 8 | New above 8 | Improved / worse / unchanged |
|---|---:|---:|---:|---:|---:|
| Inpaint | 0.982 | 329 | 8 | — | — |
| Strict CT | 0.988 | 288 | 15 | 8 | 6 / 7 / 7 |
| Strict CT with support weighting | 0.961 | 322 | 8 | 0 | 5 / 1 / 14 |

The same trace also has real missing areas. Of the 3,686 positions proposed there by Inpaint, 3,449 were in retained components. Strict refitting moved 900 and weighting moved 489. There is no target inside those gaps. All 81,771 initially valid positions were unchanged. We compared the saved geometry and review locations to separate runs of both command-line modes.

### If a second trace exists

On the [14 replication gaps](../evidence/revised/refit-paired.json) used in the [transfer comparison](transfer.md), strict CT refitting alone changed mean error from 1.249 to 1.003 and the number over four voxels from 94 to 61. It improved 12 gaps, with 38 new crossings of four voxels. With a matching trace, `transfer` reached 0.506 and 15 crossings in total. The 24 development gaps improved from 1.794 to 1.306 under strict CT refitting alone. No conclusions about human review speed or reading accuracy follow from these artificial gaps.

## Method

The solver takes bounded holes of at most 500 vertices and at most 36 positions on each axis, with a complete three-vertex collar. It samples 69 offsets along smoothed normals at five intervals per grid pitch. A structure tensor estimates relative changes in depth across neighboring profiles. A normalized 13-sample template comes from the observed collar. Seven sparse solves combine these slope and appearance estimates with a curvature penalty. The measured grid stays fixed.

A geometric check limits rotation to 30° and edge length changes to 20%. The strict screen checks native CT contrast and 5 × 5 probes per touched face. A failed position or face restricts nearby motion. After tapering, the command repeats the observations, or restores the supplied fill. It requires support for at least half the gap to continue. A final proximity check looks for contacts with remote faces, including contacts caused by restoring a different fill. None of these checks can rule out a wrong winding.

## Replay

Run each command from the project root. Permit ample space for the CT cache. Prediction is separate from scoring. The pool commands can resume from verified arrays and support disjoint lanes using `--first I --step N`.

```bash
python -m bench.refit_trial predict --fetch --out output/ct
python -m bench.refit_trial score --out output/ct
python -m bench.refit_example --study output/ct --out output/check
python -m bench.refit_panels --study output/ct --fetch --out images/refit-first.png
python -m bench.refit_panels --study output/ct --fetch --extremes --out images/refit-extremes.png
python -m bench.balance_trial predict --study output/ct --fetch --out output/weighted-ct
python -m bench.balance_trial score --study output/ct --out output/weighted-ct
python -m bench.refit_trial predict --paired --fetch --out output/ct-paired
python -m bench.refit_trial score --paired --out output/ct-paired
python -m bench.refit_fifth predict --fetch --out output/fifth
python -m bench.refit_fifth score --out output/fifth
```

The last example writes both meshes and their review files. A mesh in the study directory can contain unverified baseline fills even if some of its gaps were corrected. [Public inputs, licenses and attribution](../DATA_SOURCES.md).
