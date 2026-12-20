# Repairing small gaps in sampled papyrus

**The proposed fill reduced XYZ error on 23 of 28 scrolls for 33 × 33 gaps and on 19 of 22 for 77 × 77 gaps.** It also increased the number of large errors. Use the result as a proposal to inspect. A regular-looking mesh can follow the wrong sheet.

[Method and test fixed before scoring](https://github.com/andreaenea0/scroll-layers/blob/bf5b01e6f4306b083916cd6ee3c46396702c74b1/docs/dense-plan.md) · [Code](../scroll_layers/dense.py) · [All 501 small gaps](../evidence/dense-small.csv) · [All 126 large gaps](../evidence/dense-large.csv) · [40 development cases](../evidence/dense-development.csv)

We removed 1,292,643 known vertices from intact public ATLAS grids in the two new sets. All four methods filled every gap while preserving every retained observation. These are geometric comparisons on real scans with artificial holes at roughly two-voxel pitch. We did not test open tears or the much wider spacing common in coarse VC3D meshes here.

## What changes in the CT?

On PHerc. 826 the dark region at the center of the biharmonic fill is much smaller after the depth adjustment. The last large-gap example below shows a loss. The first row shows the native CT sampled on each triangular surface at zero offset. Colored corners mark the region that was hidden. The second row shows intersections with one XY slice at the same magnification and contrast in each column. The slice passes nearest to the reference vertex where the two proposals disagree most. Positions outside the available CT block are black.

![PHerc. 826, largest gain on a small gap](../evidence/dense-55-1.png)

## Paired results

All 627 cases were scored. We used the same surviving boundary for all four methods. Each crop has equal weight within its scroll, then each scroll has equal weight. The last three columns count individual observations or crops over the entire set. Lower values are better. The primary method is **joint**, as specified in the published plan.

| Gap | Method | XYZ RMSE | CT MAE | Worst pitch deviation | Vertices >6 voxels | Crops with any >6 | Reversed or zero normals |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 33 × 33 | Biharmonic | 0.8527 | 8.309 | 7.95% | 194 | 13 | 14 |
| 33 × 33 | Redistribution only | 0.8802 | 8.467 | 3.31% | 195 | 13 | 15 |
| 33 × 33 | CT only | 0.7790 | 7.485 | 7.91% | 338 | 21 | 14 |
| 33 × 33 | **Joint** | 0.8067 | 7.633 | 3.24% | 341 | 22 | 14 |
| 77 × 77 | Biharmonic | 2.1810 | 16.420 | 11.33% | 24188 | 81 | 27 |
| 77 × 77 | Redistribution only | 2.2160 | 16.605 | 8.00% | 24859 | 82 | 43 |
| 77 × 77 | CT only | 1.9932 | 13.775 | 11.25% | 23989 | 81 | 29 |
| 77 × 77 | **Joint** | 2.0267 | 13.970 | 7.98% | 24694 | 81 | 45 |

The small-gap result passed both prespecified conditions. The mean fell by 5.39% and 23 scrolls improved. XYZ improved in 304 of 501 crops. The error in resampling the native CT dropped in 329 crops and in the means of 25 scrolls. The largest local pitch deviation dropped in 499 crops and on all 28 scrolls. A cost of this improvement was a rise from 13 to 22 crops with any point beyond six voxels. All 13 original cases remained in this group.

On the separate 77 × 77 stress test, XYZ improved in 93 of 126 crops. CT sampling improved in 110, with a lower mean on every one of the 22 scrolls. Nonpositive normal dot products increased from 27 to 45. A low average error still warrants checking the farthest points and looking for folds.

**The two changes serve different purposes.** The CT step alone gave the lowest average XYZ and rendering errors at both sizes. Equalizing arc lengths helped limit the most extreme stretches. A reader who cares primarily about sampling can evaluate the CT-only variant with `repair(..., even=False)`. The joint method stays the primary comparison. The [full scoring definition](dense-plan.md) includes the offsets, treatment of normals and fixed selection fingerprints. The ATLAS positions provide an approximate reference for local surface geometry. The same CT informs both the fit and the sampling metric. There is no claim about recovered text.

## Five further comparisons

We used the predeclared largest gain, nearest to median paired change and largest loss per size. The first small example is above. Its XYZ RMSE changes from 2.069 to 0.947 voxels. Each example uses a shared display range across all methods, with limits taken from the pooled 0.2 and 99.8 percentiles. CT values are sampled trilinearly. The XY images show individual voxels enlarged four times.

### PHerc0841 · closest to the median change · 33 × 33

XYZ RMSE changes from 0.492 to 0.450 voxels.

![PHerc0841, closest to the median change](../evidence/dense-55-2.png)

### PHerc0483A · largest loss · 33 × 33

XYZ RMSE changes from 0.688 to 1.906 voxels.

![PHerc0483A, largest loss](../evidence/dense-55-3.png)

### PHerc0358 · largest gain · 77 × 77

XYZ RMSE changes from 1.812 to 0.515 voxels.

![PHerc0358, largest gain](../evidence/dense-107-1.png)

### PHerc0009B · closest to the median change · 77 × 77

XYZ RMSE changes from 2.386 to 2.236 voxels.

![PHerc0009B, closest to the median change](../evidence/dense-107-2.png)

### PHerc0800 · largest loss · 77 × 77

XYZ RMSE changes from 0.928 to 2.369 voxels.

![PHerc0800, largest loss](../evidence/dense-107-3.png)

## Per-scroll scores

### 33 × 33 gaps

| Scroll | Gaps | XYZ, biharmonic | XYZ, joint | XYZ wins | CT, biharmonic | CT, joint | >6 before | >6 after |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| PHerc0009B | 20 | 0.8422 | 0.8144 | 11 | 7.242 | 6.691 | 0 | 23 |
| PHerc0125 | 20 | 0.9958 | 0.9318 | 14 | 7.337 | 6.623 | 127 | 132 |
| PHerc0139 | 20 | 0.7188 | 0.6389 | 12 | 9.976 | 8.728 | 0 | 0 |
| PHerc0175A | 20 | 0.7508 | 0.6697 | 16 | 7.634 | 6.454 | 0 | 0 |
| PHerc0175B | 20 | 0.8396 | 0.7556 | 14 | 4.971 | 4.465 | 0 | 0 |
| PHerc0191 | 13 | 0.5782 | 0.5769 | 5 | 5.770 | 5.460 | 0 | 0 |
| PHerc0211 | 20 | 0.7978 | 0.7418 | 12 | 8.086 | 7.177 | 0 | 33 |
| PHerc0257 | 17 | 0.8542 | 0.7683 | 13 | 8.269 | 7.231 | 0 | 0 |
| PHerc0268 | 3 | 0.4519 | 0.4604 | 1 | 2.936 | 2.766 | 0 | 0 |
| PHerc0306B | 20 | 0.9008 | 0.9062 | 8 | 8.594 | 8.316 | 34 | 42 |
| PHerc0343 | 20 | 0.7276 | 0.6456 | 13 | 6.838 | 6.218 | 0 | 0 |
| PHerc0358 | 20 | 0.7652 | 0.7813 | 8 | 9.205 | 9.381 | 1 | 6 |
| PHerc0483A | 20 | 0.8061 | 0.7579 | 14 | 6.153 | 5.505 | 0 | 0 |
| PHerc0483B | 18 | 0.9244 | 0.7290 | 14 | 8.879 | 6.742 | 1 | 4 |
| PHerc0490A | 6 | 0.9312 | 0.9458 | 3 | 7.517 | 7.635 | 2 | 23 |
| PHerc0490B | 20 | 0.8271 | 0.8262 | 11 | 5.697 | 5.439 | 14 | 21 |
| PHerc0800 | 20 | 0.7842 | 0.7795 | 11 | 6.559 | 6.260 | 0 | 0 |
| PHerc0813 | 20 | 1.1347 | 0.9644 | 14 | 11.347 | 9.652 | 2 | 32 |
| PHerc0814 | 20 | 0.8041 | 0.7718 | 10 | 11.726 | 11.120 | 0 | 0 |
| PHerc0826 | 20 | 0.8308 | 0.7064 | 11 | 10.279 | 9.034 | 0 | 0 |
| PHerc0841 | 20 | 0.8310 | 0.7821 | 12 | 11.135 | 10.448 | 0 | 0 |
| PHerc0846A | 20 | 0.9704 | 0.9121 | 12 | 8.767 | 8.119 | 11 | 9 |
| PHerc0846B | 20 | 0.8521 | 0.7952 | 13 | 7.596 | 7.261 | 1 | 1 |
| PHerc1203 | 20 | 1.0306 | 0.9237 | 14 | 9.148 | 7.986 | 1 | 11 |
| PHerc1218 | 20 | 0.6839 | 0.6351 | 16 | 5.525 | 5.039 | 0 | 0 |
| PHerc1447 | 20 | 0.7362 | 0.7027 | 10 | 7.344 | 6.862 | 0 | 0 |
| PHerc1451 | 4 | 1.5605 | 1.7804 | 1 | 18.209 | 18.482 | 0 | 2 |
| PHerc1545 | 20 | 0.9453 | 0.8851 | 11 | 9.924 | 8.637 | 0 | 2 |

### 77 × 77 gaps

| Scroll | Gaps | XYZ, biharmonic | XYZ, joint | XYZ wins | CT, biharmonic | CT, joint | >6 before | >6 after |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| PHerc0009B | 6 | 2.2685 | 2.1238 | 4 | 14.348 | 11.974 | 1118 | 1184 |
| PHerc0125 | 6 | 2.4060 | 2.2368 | 5 | 15.424 | 13.676 | 1352 | 1436 |
| PHerc0139 | 6 | 1.8629 | 1.6518 | 6 | 18.423 | 16.556 | 563 | 383 |
| PHerc0175A | 6 | 2.5678 | 2.3546 | 4 | 15.578 | 13.274 | 2050 | 2143 |
| PHerc0175B | 6 | 3.0142 | 2.8685 | 5 | 14.940 | 12.701 | 2391 | 2417 |
| PHerc0211 | 6 | 1.6980 | 1.5556 | 4 | 15.973 | 14.455 | 146 | 126 |
| PHerc0306B | 6 | 2.9680 | 2.7937 | 4 | 20.532 | 16.241 | 2986 | 2725 |
| PHerc0343 | 5 | 1.7709 | 1.5126 | 4 | 14.665 | 12.109 | 110 | 127 |
| PHerc0358 | 6 | 2.1888 | 1.7476 | 5 | 19.467 | 13.902 | 1128 | 1029 |
| PHerc0483A | 6 | 1.6630 | 1.5019 | 5 | 10.748 | 9.295 | 187 | 209 |
| PHerc0490B | 1 | 0.9970 | 0.7091 | 1 | 6.003 | 4.524 | 0 | 0 |
| PHerc0800 | 6 | 2.4080 | 2.5033 | 3 | 15.096 | 13.352 | 1555 | 1618 |
| PHerc0813 | 6 | 2.1771 | 2.0117 | 5 | 17.839 | 14.865 | 1061 | 1073 |
| PHerc0814 | 6 | 2.3063 | 2.1207 | 4 | 23.520 | 19.614 | 1211 | 1131 |
| PHerc0826 | 6 | 2.1502 | 1.9540 | 5 | 19.404 | 16.033 | 872 | 842 |
| PHerc0841 | 6 | 2.6971 | 2.7190 | 5 | 25.342 | 22.386 | 2392 | 2321 |
| PHerc0846A | 6 | 2.2472 | 2.1302 | 3 | 16.349 | 14.324 | 753 | 902 |
| PHerc0846B | 6 | 2.3403 | 2.3405 | 2 | 17.345 | 16.019 | 1320 | 1559 |
| PHerc1203 | 6 | 2.8474 | 2.6244 | 6 | 18.431 | 16.377 | 2060 | 1894 |
| PHerc1218 | 6 | 1.7925 | 1.6858 | 5 | 10.953 | 9.798 | 255 | 436 |
| PHerc1447 | 6 | 1.8024 | 1.7793 | 3 | 15.078 | 12.944 | 92 | 445 |
| PHerc1545 | 6 | 1.8080 | 1.6627 | 5 | 15.775 | 12.914 | 586 | 694 |

## Reproduce

The [commands in the plan](dense-plan.md#replay) generate the three numerical tables. The CSV files also contain the SHA-256 digest of each native window, in contiguous ZYX order. Use the following commands after producing the two new tables.

```sh
python -m bench.dense_panels ../cache small small.csv figures
python -m bench.dense_panels ../cache large large.csv figures
```

[Source credits and reuse](../DATA_SOURCES.md) · [Panel code](../bench/dense_panels.py) · [ScrollJoin's original comparison](https://github.com/MuhittinYilmazer/ScrollJoin/blob/fc725e93de139fb901fdd63265b28c8f585b3091/experiments/holes/recovery.md)
