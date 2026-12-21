# Crossing a narrow gap on PHerc. 332

At 256 contacts on [hand-traced sections](https://dl.ash2txt.org/datasets/spiral_datasets/PHerc0332/20251211183505/README.md), **two marks on the entry side** were enough to find both exits within two voxels in **188/512 directions** with Ribbon, versus **105** for its initial guide and **69** with independent tensor tracking. The comparisons use existing geometric reference lines. There was no new human assessment.

A different question arises if both sheets are visible again on the far side. [Use four marks](#four-marks) to interpolate the difficult part.

[Try it locally in VC3D](ribbon.md#try-a-real-development-case) · [Frozen first test](https://github.com/andreaenea0/scroll-layers/blob/9f7b10d798fda380fc52f0fb601fc5ca52846b10/recto/winding/ribbon.md) · [All 45 nonempty confirmation sections](ribbon.csv)

## Two marks

Each direction starts with both sheets identified. A double exit requires median absolute radial error ≤2 on each sheet over the last eight samples. The test includes 512 directions from 256 sites. **141** sites passed in at least one direction, **47** in both. The multiple samples along a path and both directions from the same site are correlated.

| Method | Double exits /512 | Individual /1,024 | Sites passing from either end | Sites passing from both ends | Individual exits over 6 | Individual exits favoring opposite side |
|---|---:|---:|---:|---:|---:|---:|
| Static | 10 | 62 | 8 | 2 | 839 | 385 |
| Farnebäck | 46 | 290 | 35 | 11 | 264 | 82 |
| Independent tensor | 69 | 355 | 54 | 15 | 255 | 96 |
| Coupled guide | 105 | 380 | 78 | 27 | 183 | 56 |
| Split corrections | 174 | 545 | 126 | 48 | 165 | 55 |
| No center | 176 | 544 | 128 | 48 | 167 | 57 |
| Ribbon | 188 | 550 | 141 | 47 | 156 | 39 |

Versus the coupled guide, Ribbon gained 117 directions and lost 34. Double exits increased on 36 sections, decreased on three and tied on six. Against independent tensor propagation the corresponding section counts were 37, four and four. The comparisons use identical input frames. The guide already knows roughly where to expect the narrowing.

### Interior and exit together

These counts cover **147,456** positions, excluding every starting mark. A warning means the prediction was closer to the opposite reference by more than two voxels. An exit warning in the previous table requires this in at least five of the last eight rows. There are **33,808** positions at reference gaps below eight voxels.

| Method | Within 2 | Over 6 | Warnings | Within 2 at gap <8 | Over 6 at gap <8 | Midpoint within 2 /1,024 | MAE |
|---|---:|---:|---:|---:|---:|---:|---:|
| Static | 27,228 | 85,702 | 35,105 | 3,790 | 22,212 | 105 | 10.765 |
| Farnebäck | 73,657 | 18,364 | 4,498 | 15,098 | 4,531 | 430 | 2.928 |
| Independent tensor | 82,253 | 18,071 | 6,888 | 18,211 | 4,081 | 550 | 2.819 |
| Coupled guide | 80,757 | 11,886 | 3,165 | 16,850 | 2,847 | 569 | 2.475 |
| Split corrections | 94,712 | 11,340 | 3,953 | 19,601 | 2,821 | 620 | 2.218 |
| No center | 92,321 | 11,756 | 2,967 | 17,558 | 3,449 | 537 | 2.269 |
| Ribbon | 93,307 | 10,543 | 2,734 | 18,704 | 2,551 | 611 | 2.192 |

Both primary checks passed. The split correction ablation had **more** positions near the target and one more site successful in both directions. Coupling reduced warnings from 3,953 to 2,734, reduced errors over six from 11,340 to 10,543 and increased double exits from 174 to 188. For a point-by-point objective, split corrections can be preferable.

### Tightest sites

| Method | Double exits, central gap <6 /270 | Double exits, remaining /242 | Near, gap <6 sites | Far, gap <6 sites | Warnings, gap <6 sites |
|---|---:|---:|---:|---:|---:|
| Static | 5 | 5 | 14,057 | 46,465 | 19,354 |
| Farnebäck | 23 | 23 | 37,706 | 10,322 | 2,386 |
| Independent tensor | 23 | 46 | 41,045 | 11,229 | 4,425 |
| Coupled guide | 55 | 50 | 39,698 | 7,512 | 1,921 |
| Split corrections | 75 | 99 | 47,736 | 7,363 | 2,594 |
| No center | 77 | 99 | 45,912 | 7,753 | 1,937 |
| Ribbon | 88 | 100 | 46,754 | 6,813 | 1,735 |

The last three columns include all unmarked rows at the 135 sites selected by central gap. The proximity warning is mathematically unable to identify some swaps when the two reference depths themselves are extremely close.

## Four marks

Add the two marks at the far end of each strip. Each method now gets exactly the same four points. We measure how well it reconstructs the middle, **excluding both endpoints**. This changes the task, so the numbers do not estimate the accuracy of automatic exits.

[Protocol before reading confirmation scores](https://github.com/andreaenea0/scroll-layers/blob/3d1eee9174baedefa08e8c4186c6132390f39268/recto/winding/ribbon.md#when-both-sheets-are-marked-again-after-contact) · [Per-section counts for the main comparisons](ribbon-span.csv)

On the 33 central rows of each trial, **63.13%** had both traces within two voxels, versus **46.32%** with linearly blended forward and reverse predictions and **55.75%** when the same blend was given the taper. Across all 143 interior rows, individual errors over six fell from 2,295 and 1,815 to **1,544**. Both predeclared tests passed. One important result went the other way. The regular blend produced **59** warnings about the opposite side and the joint four-mark solver produced **307**, concentrated at seven sites.

### In the middle

| Method | Both within 2 /16,896 rows | Individual hits /33,792 | Over 6 | Warnings | Sites won / lost by four-mark Ribbon against this method |
|---|---:|---:|---:|---:|---:|
| Linear | 222 | 7,152 | 14,098 | 3,464 | 236 / 2 |
| Two one-way traces | 7,827 | 22,854 | 743 | 45 | 154 / 55 |
| Two traces with taper | 9,419 | 24,071 | 358 | 412 | 130 / 75 |
| Four-mark guide | 9,158 | 23,706 | 379 | 247 | 140 / 78 |
| No center | 7,556 | 23,122 | 804 | 28 | 168 / 48 |
| Four-mark Ribbon | 10,666 | 26,062 | 362 | 212 | 0 / 0 |
| Center at 0.4 | 9,656 | 25,030 | 369 | 173 | 150 / 48 |
| Center at 0.6 | 9,642 | 25,010 | 363 | 167 | 156 / 42 |

### Across the interior

| Method | Both within 2 /73,216 rows | Individual hits /146,432 | Over 6 | Sites with error over 6 | Warnings | Sites with warning | Mean absolute error |
|---|---:|---:|---:|---:|---:|---:|---:|
| Linear | 15,050 | 56,634 | 35,348 | 230 | 8,242 | 88 | 4.283 |
| Two one-way traces | 40,199 | 106,718 | 2,295 | 50 | 59 | 4 | 1.527 |
| Two traces with taper | 41,380 | 107,317 | 1,815 | 40 | 447 | 14 | 1.499 |
| Four-mark guide | 40,532 | 106,052 | 1,944 | 40 | 273 | 9 | 1.508 |
| No center | 44,079 | 113,178 | 2,166 | 45 | 44 | 2 | 1.385 |
| Four-mark Ribbon | 47,043 | 115,837 | 1,544 | 33 | 307 | 7 | 1.300 |
| Center at 0.4 | 45,073 | 113,389 | 1,832 | 51 | 267 | 9 | 1.356 |
| Center at 0.6 | 45,082 | 113,383 | 1,832 | 53 | 266 | 11 | 1.356 |

The temporal prior matters. Removing it reduced opposite-side warnings from 307 to 44, while losing 3,110 central rows with both hits. An operator who cannot identify where the sheets approach should try `--no-center` and check both tracks. Never use a low estimated uncertainty as proof of identity. The solver can shift both lines together.

## Scope

All 45 nonempty confirmation sections come from one scan. The benchmark selects places with two ordered depths, a known compression near mid-trace and separated ends. Reference points interpolate the manually drawn lines. They do not independently establish the face of each papyrus fiber. The measurements quantify local geometric continuation in this setting. They cannot establish readable text or successful tracing of an entire winding.

[Source terms and credit](ribbon.md#credit) · [Recreate the samples](ribbon.md#test-fixed-before-scoring-the-remaining-256-sites) · [Run the four-mark test](ribbon.md#when-both-sheets-are-marked-again-after-contact)
