# Follow a layer through an irregular gap

**Coverage update.** Six PHerc. 1447 placements require samples outside the scan. The original irregular command stops there. See the [failure report and secondary accounting](profile-boundary.md) for a replay of every intended placement.

A single CT profile may intersect several layers. Choosing the brightest peak can pull a reconstruction across the space between them. Here we estimate the small shift that aligns **neighboring profiles**. We integrate those shifts across the hole with all observed coordinates fixed.

This page locks the [method](../scroll_layers/profile_match.py), [sampling](../bench/profile_set.py) and [scorer](../bench/profile_match.py) before evaluating the two new cohorts and applying this method to the earlier Inpaint set. We inspected the source files, sizes, available placements and sampling feasibility beforehand. Some of these scans and surfaces have been used for other experiments. This is a geometric recovery test on public data. It cannot certify which ancient sheet is present in an actual void.

## Method

Start from fixed-rim biharmonic interpolation, called **plate** in the output. At 20-voxel pitch, sample four intervals per grid edge in a cubic interpolation of the seed grid. Along their local normals, read the 8-bit response of the public M7 surface model from −50 to +50 native voxels. Align adjacent profiles with a clipped squared difference, favor modest shifts, and estimate a subvoxel minimum. Add the four shifts along each edge. Weight more sharply defined matches more heavily. Integrate the resulting edge differences with a penalty on curvature, using the observed rim as a zero boundary condition. Recenter the comparison and repeat, four solves in all. Apply the final normal displacement to the seed. This uses M7 as an external model. We do not know which of these surfaces may have contributed to it.

At pitch 2 use the **raw scan** with one interval per edge, offsets −18 to +18 and three solves. This avoids dependence on a published prediction volume for fine surfaces. The parameters for both spacings are in the same file. Our code fits no learned weights.

We developed this on the [ScrollJoin recovery sets](https://github.com/MuhittinYilmazer/ScrollJoin/blob/fc725e93de139fb901fdd63265b28c8f585b3091/experiments/holes/recovery.md) including 48 irregular transplants on PHerc. 139 and 814. The new implementation reproduced the published biharmonic RMSE and maximum error for all 48. We tried multiple settings, then selected one M7 configuration for both scans. It lowered RMSE on 46 of 48 vs that baseline. We also examined the earlier 40 + 627 [fine cases](dense.md). All of those are development evidence for this revision.

## Fixed comparisons

| Cohort | Source | Number | Masked vertices | Comparison |
| --- | --- | ---: | ---: | --- |
| Irregular, primary | Six additional pitch-20 scrolls, real masks placed on complete grids | 233 | 45,002 | M7 profile matching vs plate |
| Fine, separate test | 21 ATLAS scrolls, new 89 × 89 windows, center 63 × 63 removed | 356 | 1,412,964 | Raw CT profile matching vs plate and the earlier joint fill |
| Paired, retrospective comparison | Earlier [VC3D Inpaint test](paired.md) on PHerc. 500 P2 and 814 | 141 | 16,297 | M7 profile matching vs the recorded Inpaint, biharmonic and corrected estimates |

**Irregular.** Take all 100 interior eight-connected holes of the seven additional PHerc. 814 files in [ScrollJoin's second file list](https://github.com/MuhittinYilmazer/ScrollJoin/blob/fc725e93de139fb901fdd63265b28c8f585b3091/scrolljoin/sections.py), omitting the designated duplicate. Four files have internal holes. Try all masks on each of six other scrolls, largest first, with three cells of observed margin. Use the fixed random order in the selector and reject intersecting 3D bounding boxes within a scroll. Of 600 potential placements, 233 fit under this rule. The other 367 do not enter scoring. The placements are PHerc. 211 (9), 306B (59), 343 (13), 800 (21), 841 (33) and 1447 (98). Selecting intact rectangles uses reference validity and the exclusion test uses their 3D bounds. Each prediction receives only the surviving grid and M7 samples. No interpolation error enters selection. The [manifest](../bench/profile-files.json) pins all 84 input files.

**Fine.** Exclude the padded boxes of all 667 prior windows. Use the [same selector](../bench/dense_cases.py) with side 89 and a cap of 20 per scroll. Leave 13 fixed rows and columns around each gap. Evaluate the original biharmonic and joint solvers on every case. The fine and irregular studies have separate splits. They can share scans.

**Decisions.** For the primary set compute XYZ RMSE per placement, average within each scroll and average the six scroll means equally. Require a lower equal-scroll mean than plate, a lower mean on at least four of six scrolls and no increase in the number of cases with any error greater than 20 voxels. Apply the same averaging to the fine set, requiring lower XYZ and CT MAE than both controls and lower XYZ than plate on at least 11 of 21 scrolls. Report all counts of vertices beyond six voxels even when the averages improve. CT MAE uses offsets −2, 0 and +2 along each output's own normals and the reference normals, as in the [earlier test](dense-plan.md). The CT metric uses the same acquisition as the fit.

For the retrospective set report mean absolute displacement along the reference normal, pooling the 16,297 removed vertices as in the [original scores](../evidence/revised/paired-native.json). Include per-scan results and the number of improved and worsened cases. The new method receives no donor. Never count that set as a fresh trial. No cases may be replaced or dropped. Include failures, nonpositive normal dot products and the worst examples. An incomplete cohort cannot pass.

The two new selection fingerprints use compact sorted-key JSON and a trailing newline.

```text
irregular e0dc654dbac20785e99cae5c40ae53c86e44d38cf2a2012cac404fb81bf1b7d3
fine      9b09d3cd0d49d103a45cc20cc229b58cc252bd9a556ea3015b4814934f757cab
```

## Reproduce

Run from the repository root with Python 3.10+ and a C++17 compiler. Use a new output name per run. Use a cache outside this repository. Expect several GB for the coarse inputs. The fine set uses all 18 pinned parquet files and many GB of native CT blocks. Omit `--fetch` to stay offline.

```sh
python -m pip install -e '.[benchmark,zarr,vc3d]'
python -m bench.profile_match ../cache irregular irregular.csv --fetch
python -m bench.profile_match ../cache fine fine.csv --fetch
python -m bench.profile_match ../cache paired paired.csv --fetch
```

[Data sources and credits](../DATA_SOURCES.md). Public model predictions remain under the terms of their source. All measurements here refer to digital reference surfaces.
