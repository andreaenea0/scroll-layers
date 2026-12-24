# Following the same CT signal across a missing region

**The fine-grid test passed on 356 new gaps. The pitch-20 test failed its coverage requirement.** On a separate set of 141 earlier gaps the new method leaves 52.8% less mean error along the surface normal than VC3D Inpaint with the published normal grids. (An earlier version said 67.3%: those Inpaint runs [had no normal grids](paired.md#correction-22-december-2026).) Real gaps still require inspection.

[Try on an actual mesh](mend.md) · [Frozen tests](https://github.com/andreaenea0/scroll-layers/blob/70f00515ed019b9e35510f86c6c020f061a2e7ec/docs/profile-plan.md) · [Solver](../scroll_layers/profile_match.py) · [Attribution](../DATA_SOURCES.md)

## Raw CT at two-voxel pitch

We erased the middle 63 × 63 vertices in 356 intact patches, excluding the previous 667 padded boxes. At each step we match a profile in the native CT to a nearby one and solve for an offset field that agrees with those shifts and the fixed rim. No pretrained surface model or second trace enters this test.

On **all 21 scrolls** the new method lowered mean XYZ error against both controls. It also improved CT sampling on all 21 against biharmonic interpolation and on 17 of 21 against our previous joint fill. Errors use the [fixed measurements](profile-plan.md) on the same 1,412,964 withheld vertices. The first two columns of measurements average crop scores equally within each scroll, then average the scrolls equally. Counts pool all vertices or cases.

| Method | XYZ RMSE | CT MAE | Vertices >6 voxels | Cases with any >6 | Vertices >8 | Nonpositive normal dots |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Biharmonic | 1.7275 | 14.219 | 17,350 | 131 | 4,405 | 32 |
| Previous joint fill | 1.5676 | 12.255 | 18,996 | 137 | 5,120 | 50 |
| Profile matching | 1.3700 | 11.627 | 6,571 | 81 | 1,118 | 31 |

XYZ improved over biharmonic interpolation in **349 of 356** cases and over the previous fill in **269 of 356**. CT sampling improved in 342 and 207 cases respectively. The previous fill still had lower average CT error on PHerc. 125, 175B, 343 and 846A. These comparisons concern geometry and CT appearance. A better sampled image alone cannot identify the correct winding or establish a reading.

[All 1,068 method rows](../evidence/profile-fine.csv) · [Previous method](dense.md)

### Surface and transverse views

The three examples show the largest XYZ gain, the change nearest the median and the largest loss against biharmonic interpolation. We chose this display rule after testing. Each top row samples the CT on the indicated surface. Corners outline the hidden region. Each bottom row overlays the triangle intersections on a single native XY section through the place where the proposals differ most. All columns in one panel share a display window. The [display procedure](dense.md#five-further-comparisons) is the same as for the earlier trial.

**PHerc0841** · Largest gain. XYZ RMSE changes from 3.440 to 1.622 voxels.

![PHerc0841 surface and transverse section](../evidence/profile-fine-1.png)

**PHerc0813** · Near the median. XYZ RMSE changes from 0.800 to 0.498 voxels.

![PHerc0813 surface and transverse section](../evidence/profile-fine-2.png)

**PHerc0009B** · Largest loss. XYZ RMSE changes from 1.932 to 2.210 voxels.

![PHerc0009B surface and transverse section](../evidence/profile-fine-3.png)

### Every fine-grid scroll

| Scroll | Cases | XYZ plate | XYZ joint | XYZ profile | CT plate | CT joint | CT profile | XYZ wins vs plate |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| PHerc0009B | 20 | 1.972 | 1.910 | 1.724 | 12.548 | 11.512 | 11.453 | 18 |
| PHerc0125 | 20 | 2.090 | 1.926 | 1.797 | 13.429 | 12.124 | 12.210 | 20 |
| PHerc0139 | 20 | 1.824 | 1.528 | 1.105 | 20.318 | 17.060 | 13.994 | 19 |
| PHerc0175A | 20 | 1.750 | 1.488 | 1.332 | 14.994 | 12.287 | 11.929 | 20 |
| PHerc0175B | 20 | 1.582 | 1.430 | 1.398 | 9.093 | 7.595 | 7.789 | 20 |
| PHerc0211 | 7 | 1.508 | 1.416 | 1.269 | 12.631 | 11.568 | 11.056 | 6 |
| PHerc0306B | 20 | 1.505 | 1.378 | 1.256 | 13.115 | 11.357 | 11.071 | 19 |
| PHerc0343 | 1 | 1.698 | 1.469 | 1.463 | 10.449 | 8.251 | 8.793 | 1 |
| PHerc0358 | 3 | 1.822 | 1.446 | 1.315 | 14.785 | 12.801 | 10.227 | 3 |
| PHerc0483A | 5 | 1.611 | 1.463 | 1.324 | 13.610 | 11.442 | 10.917 | 5 |
| PHerc0800 | 20 | 1.691 | 1.666 | 1.384 | 10.821 | 9.975 | 9.158 | 20 |
| PHerc0813 | 20 | 1.535 | 1.419 | 1.197 | 13.779 | 11.857 | 11.078 | 20 |
| PHerc0814 | 20 | 1.749 | 1.597 | 1.330 | 19.721 | 16.833 | 16.369 | 20 |
| PHerc0826 | 20 | 1.521 | 1.412 | 1.143 | 16.340 | 14.199 | 12.847 | 20 |
| PHerc0841 | 20 | 2.177 | 2.103 | 1.572 | 20.552 | 18.110 | 16.574 | 20 |
| PHerc0846A | 20 | 1.830 | 1.675 | 1.529 | 13.526 | 11.750 | 11.777 | 20 |
| PHerc0846B | 20 | 1.677 | 1.509 | 1.384 | 13.444 | 11.508 | 11.195 | 20 |
| PHerc1203 | 20 | 1.796 | 1.603 | 1.355 | 15.585 | 13.169 | 12.723 | 20 |
| PHerc1218 | 20 | 1.759 | 1.627 | 1.452 | 11.669 | 10.172 | 9.895 | 20 |
| PHerc1447 | 20 | 1.564 | 1.401 | 1.137 | 13.335 | 10.996 | 10.662 | 19 |
| PHerc1545 | 20 | 1.619 | 1.455 | 1.303 | 14.845 | 12.785 | 12.445 | 19 |

## Earlier VC3D Inpaint cases

We returned to the [same 141 discs](paired.md) and their published per-case scores. We reconstructed the punctured inputs and checked the normal-error mean for the biharmonic reference on **every case** against the recorded table. All 141 matched exactly. We used the original recorded VC3D outputs for comparison. No second trace or donor enters profile matching. Those Inpaint runs had no normal grids. [With the published grids](paired.md#correction-22-december-2026) the pooled Inpaint error is 3.793 over all cases, 4.678 on PHerc0500P2 and 1.130 on PHerc0814, and profile matching is better on 119 and worse on 22. The M7 data come from the same registered volume used for Inpaint. There is no claim of independence from the training set of that model.

The quantity here is **mean absolute displacement along the reference normal**, pooled by vertex. It differs from XYZ RMSE. The combined method uses our earlier corrections with an optional second trace.

| Source | Cases | Vertices | VC3D Inpaint, no normal grids | Combined, from that | Biharmonic | Profile | Better / worse vs that Inpaint |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| all | 141 | 16297 | 5.4792 | 3.1749 | 2.4327 | 1.7903 | 129 / 12 |
| PHerc0500P2 | 109 | 12233 | 6.1233 | 3.7860 | 2.0181 | 2.1138 | 98 / 11 |
| PHerc0814 | 32 | 4064 | 3.5404 | 1.3353 | 3.6805 | 0.8167 | 31 / 1 |

Profile matching improved 91 cases against biharmonic interpolation and lost 50. On PHerc. 500 P2, **biharmonic interpolation still gave the lower pooled normal error**. Related traces may overlap. The result is a retrospective comparison on a single selected workload.

[Raw profile scores](../evidence/profile-paired.csv) · [Original VC3D results and per-case IDs](../evidence/revised/paired-native.json)

## Irregular masks on six other scrolls

The prespecified 233-case evaluation required full coverage. Six PHerc. 1447 cases ran past the M7 volume. The [six-abstention replay](profile-boundary.md) then exposed two additional cases, `00-13` and `00-05`, in which all sampled predictions were zero. It also stopped. Both tests remain unsuccessful.

For diagnosis we kept every placement and used the unchanged control for the eight unsupported gaps (548 vertices). The [diagnostic table](../evidence/profile-irregular.csv) records both methods with identical hashes in those eight rows of paired results. We did not retune the model or substitute masks. The 225 actual matches gave 145 wins and 80 losses. Table values are means over all intended placements in each scan.

| Scroll | Cases | Abstentions | Biharmonic XYZ | Profile or tie | Wins | Vertices >20 before | Vertices >20 after |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| PHerc0211 | 9 | 0 | 3.959 | 2.211 | 6 | 175 | 59 |
| PHerc0306B | 59 | 0 | 2.662 | 2.268 | 41 | 194 | 167 |
| PHerc0343 | 13 | 0 | 4.046 | 2.676 | 9 | 314 | 61 |
| PHerc0800 | 21 | 0 | 1.376 | 0.772 | 16 | 0 | 0 |
| PHerc0841 | 33 | 0 | 5.100 | 3.897 | 21 | 661 | 207 |
| PHerc1447 | 98 | 8 | 3.272 | 2.940 | 52 | 521 | 150 |

Equal-scroll XYZ RMSE changed from **3.403 to 2.461 voxels**. Cases with an error above one nominal pitch changed from 37 to 29. The worst point still missed by 190.52 voxels on PHerc. 306B mask `02-18`. PHerc. 1447 mask `03-06` had the largest paired loss, from 1.380 to 5.283 RMSE. The ten nonpositive normal products across all masks remained ten. The [practical command](mend.md) adds rejection checks. Its screened outputs are a different task from these uncensored tests.

## Reproduce the result tables

Use the [installation and cache instructions](profile-plan.md#reproduce). The explicit diagnostic switch keeps both causes of abstention visible. The final command regenerates the three display examples.

```sh
python -m bench.profile_match ../cache fine fine.csv --fetch
python -m bench.profile_match ../cache paired paired.csv --fetch
python -m bench.profile_boundary ../cache irregular.csv --fetch --diagnostic
python -m bench.profile_panels ../cache fine.csv figures
```

[Profile scorer](../bench/profile_match.py) · [Diagnostic scorer](../bench/profile_boundary.py) · [Display code](../bench/profile_panels.py) · [Data credits](../DATA_SOURCES.md)
