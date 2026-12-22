# Following the same sheet through a stack of ridges

A high surface probability can land on the wrong side of a contact. The [CT graph](ribbon-846b.md) already decides which sheet the five marks request. We now let the neighboring sheets constrain that decision. The [ordinal solver](ribbon_ordinal.py) converts successive peaks into a local wave and estimates the number of cycles as well as the fraction of a cycle. It aligns nearby profiles, then enforces the five marks. The extra input is the public M7 surface prediction on the same scan.

## What we optimized

On the first rectangle in PHerc. 846B we explored several ways of integrating phases, matching displacements and anchoring a chart. We selected settings using geometric errors on this rectangle. Of 155,123 reference vertices, the fraction within four voxels along the chart's depth axis increased from **69.05% to 89.43%**. The correction gained 37,145 and lost 5,532, with 138,726 correct after the update. Errors of at least nine voxels fell from 13.85% to 1.79%. The 90th percentile fell from 11.40 to 4.11 voxels. The largest remaining error is 26.30 voxels. Two runs returned the same array.

This is a development result. It does not show generalization or measure reading. The estimator has no access to the mesh beyond five integer positions and the camera. We make no claim that the public M7 model has never seen this scan or similar surface labels.

## Transfer decision fixed before scoring the lower rectangle

- Keep the same CT estimator, the linked ordinal solver, all their parameters and the same public M7 volume. Work on 20250804142305, in native ZYX. The first rectangle covers the region of lines 2 and 3 of [the published page](sign-846b.md). Use a separate region of this page, around lines 6 and 7. We looked at sign positions and the shape and extent of this bend to choose a camera. We also know results with the entire published mesh.
- Center at (4352, 3328, 3584). Down, right and depth are −Z, −X and +Y. Use chart coordinates from −576 to 576 and −1472 to 1472, inclusive, at pitch 4. Project all valid public vertices. Take the nearest projected vertex to each of five sites on the transverse center line at columns −1152, −576, 0, 576 and 1152, then round the three native coordinates. The five Z coordinates span one voxel.
- Use level 2 CT from the full native box [3584, 5120) × [2560, 4608) × [2048, 5120). Sample the official 20260413222639 surface-m7-L0-th0.2 prediction from −64 to 64 at step 2 along each camera ray around the resulting CT graph. As on the top rectangle use the even Z and X lattice and interpolate in Y. These lower rays already lie on that lattice. Keep the 65 rounded uint8 scores.
- Evaluate all 161,812 valid reference vertices whose projections are inside the rectangle. Include multiple depths at a single projected coordinate. Use absolute depth error with bilinear interpolation. Compare the CT graph with and without the ordinal correction. Count any missing position as a miss. Report within four voxels, at least nine voxels, median and 90th percentile, including the fraction within four for positions at least 160 voxels away from the transverse line.
- Call this a useful transfer if the correction reaches **70% within four**, improves that fraction by **at least five percentage points**, improves the distant fraction and reduces errors of at least nine voxels. Report failures regardless of any later revision. This test is within one scan, on a curved surface that can fold back in the chosen projection. No ink prediction, sign identity or box enters either fit.

## Lower rectangle result

**60.14% within four voxels, short of the required 70%.** The correction helped on the sharper bend, but failed our [transfer test](https://github.com/andreaenea0/scroll-layers/blob/7a668023d9ebe5aef580a0ae8b52c77712cc00e3/recto/winding/ribbon-ordinal.md). These are [all 161,812 vertices](ribbon-ordinal-lower.json), including the multiple depths that project onto the same part of the chart.

| Five marks on the same scan | Within 4 | Error ≥9 | Within 4 away from marks | Median absolute error | 90th percentile |
|---|---:|---:|---:|---:|---:|
| CT | 76,023 (46.98%) | 39.68% | 41.76% | 4.70 | 36.37 |
| CT and M7 | 97,311 (60.14%) | 15.98% | 58.49% | 2.93 | 12.56 |

The last two columns use native voxels. Of 117,480 points at least 160 voxels away from the transverse line, 49,057 and 68,712 were within four. In all we gained 38,204 correct depths and lost 16,916. Both fits honored all five marks. Both had an extreme error of about 540 voxels. A one-depth chart cannot represent both branches of a fold at once. These numbers include the cost of choosing that representation.

Every one of 212,993 lower rays had all 65 M7 samples. No decoded all-zero blocks occurred in the 257 blocks. We regenerated the profile array from the cache with support tracking and checked exact equality. Its SHA-256 begins `fe01fa9f79f5`. The corrected height array begins `d3a8f77d19fd`. The geometry result and the following recognition test use different measurements.

## Reproduce the depth test

Use the [environment and verified WSM files](ribbon-846b-results.md#reproduce-the-two-lines). Install numcodecs for the Blosc-compressed M7 volume. Each region has its own cache and its own directory containing only the mark file at the start of reconstruction. The [mark extractor](ribbon_marks_lower.py) also writes a separate reference file for evaluation. This example starts with the more difficult lower chart.

```sh
export OPENBLAS_NUM_THREADS=1
python3 -m recto.winding.ribbon_marks_lower wsm-data ref-low
mkdir low
cp ref-low/mid5.json low/
python3 -m recto.winding.ribbon_lower low coarse-low
python3 -m recto.winding.ribbon_m7 low surfaces-low --lower
python3 -m recto.winding.ribbon_ordinal --chart low --output low/ordinal.npy
python3 -m recto.winding.ribbon_ordinal_score ref-low low low/ordinal.npy --lower
```

For the development chart, start after the first `ribbon_scan` command of the [two-line study](ribbon-846b-results.md#reproduce-the-two-lines). Native CT and ink predictions are unnecessary for this geometry test.

```sh
python3 -m recto.winding.ribbon_m7 work surfaces-top
python3 -m recto.winding.ribbon_ordinal --chart work --output work/ordinal.npy
python3 -m recto.winding.ribbon_ordinal_score reference work work/ordinal.npy
```

The [sampler](ribbon_m7.py) uses a compact volume on the development rectangle. It reads 271 public M7 blocks and retains every other Z and X position around a preliminary envelope, with Y at native pitch. On this chart 99.7835% of the requested samples fit in that volume. It fills out-of-band samples with zero. Both the sampler and the [scorer](ribbon_ordinal_score.py) were rerun. The hashes of the uint8 score array and the float32 ordinal result in C order begin `5154cf0c6616` and `75462b5c0016`. The lower camera rays are axis-aligned. Each sample there needs only its two Y neighbors. The [development counts](ribbon-ordinal-top.json) include recoveries and losses.

### Which M7 values were actually present?

All 244,881 center positions had a finite interpolation. The fraction with **all 65** samples was smaller, 226,704 / 244,881 (92.58%). The cache now preserves a per-offset `in_band` mask and `zero_blocks_zyx`, the list of decoded all-zero source blocks. Zarr fill for an absent key and a physically stored empty block can give the same digest. None of the 271 upper blocks had that digest. The mask is a sampling diagnostic. The fixed solver still uses the original zero-filled scores.

After scoring, we checked the 141,922 reference vertices for which bilinear support came entirely from complete profiles (interpolated full-profile mask above 0.9999999). On those vertices CT alone reached **100,468 / 141,922 (70.79%)** within four, and the M7 correction reached **126,834 / 141,922 (89.37%)**. This sensitivity check excludes the edges most likely to be difficult. It does not replace the full comparison. The stored score array was reproduced exactly when the support fields were added.

## Fixed downstream question

Does more accurate tracing help a reader? This follow-up precedes the full-support sign and order results. Use the same frozen Argus v3 and O5, all native samples, the 352-pixel square and identical ±12 controls from the [CT experiment](ribbon-846b-results.md#follow-up-fixed-before-scoring-full-support). Score all 16 known signs on lines 2 and 3 of the ordinal development chart. Repeat the [same order search](ribbon-order.md), including the exact same windows and cutoffs. Require a strictly higher pair count at center than with the uncorrected graph to claim an improvement in the square test. Report the two exact order rankings separately. The original CT result remains the primary order test.

For the other chart use all **15** sure signs on lines 6 and 7. Use their centers only for evaluation. All 15 squares must be complete or the test fails. Require more than 70% pairs correct, one-sided permutation p below 0.05, strictly more pairs than either displacement and the constant square and at least four correct first choices among 24 letters. Report the six confirmed positions separately. This tests identification at known centers on the same scan. There is no search for new text here.

### Upper rectangle, lines 2 and 3

**At known centers, the ordinal fit improved the pair score from 81 to 94 of 106. Without centers we failed to recover the order.** Both conclusions refer to the [fixed follow-up](https://github.com/andreaenea0/scroll-layers/blob/597db77023ea0cca1367650db4cd678af18bb8a5/recto/winding/ribbon-ordinal.md#fixed-downstream-question) on the development rectangle. The ordinal map has 4,165,628 valid sites, 495 native CT blocks and 1,008 Argus calls. It took about 20 minutes here after staging. Each score below uses all 16 signs. [Counts and ranks](ribbon-ordinal-reading.json).

| View | Correct assignments among different-sign pairs | Confirmed subset | First choices out of 16 | Pair permutation p |
|---|---:|---:|---:|---:|
| Original centered CT graph | 81/106 | 36/50 | 3 | 0.0074 |
| Ordinal graph, center | 94/106 | 46/50 | 3 | 0.000100 |
| Ordinal −12 | 44/106 | 22/50 | 0 | 0.7876 |
| Ordinal +12 | 53/106 | 27/50 | 2 | 0.5196 |
| Constant | 53/106 | 25/50 | 0 | 1 |

Line 2 increased from 15 to 20 of 22 pairs. Line 3 fell from 24 to 23 of 26. The pair count includes comparisons across the two lines. Pairs share signs and are dependent. In 10,000 within-canvas shuffles none equaled the centered ordinal score. This tests the association between the centered patches and the labels. It does not establish significance for the improvement over the first fit. Neither graph reached the earlier target of four first choices. Sign boxes and hand traces were made with the aid of ink predictions on this same scroll.

| Search without sign positions | Line 2 rank of 1,680 | Line 3 rank of 10,080 | Joint rank of 16,934,400 | Joint tail |
|---|---:|---:|---:|---:|
| [Original CT](ribbon-order.md) | 655 | 982 | 1,631,541 | 9.63% |
| Ordinal center | 256 | 1,751 | 1,557,189 | 9.20% |
| Ordinal −12 | 633 | 5,610 | 7,931,880 | 46.84% |
| Ordinal +12 | 887 | 6,956 | 11,774,872 | 69.53% |
| Constant | 1,680 | 10,080 | 16,934,400 | 100% |

Each ordinal center rank missed the best 5%, and the joint rank missed 1%. The search knows the set of signs, including repetitions, in each line. These tests give no transcription and no evidence for a new letter.

### Lower rectangle, lines 6 and 7

**The known-center test passed.** Reconstructing the surface from five simulated marks missed its separate 70% geometry target. The measured ink on that estimate still gave 78 correct assignments out of 97, 80.4%, including 13 of 15 among the six signs also credited to Koenders. The judge picked 4 of 15 first out of 24. It needed at least four. These are [all results and sample counts](ribbon-ordinal-lower-signs.json) for the [fixed test](https://github.com/andreaenea0/scroll-layers/blob/5f58066a633494e4e4ef272d8435880e022352bf/recto/winding/ribbon-ordinal.md#fixed-downstream-question).

| View | Correct pairs of 97 | Line 6 of 27 | Line 7 of 20 | Confirmed pairs of 15 | First of 24, all / confirmed | Permutation p |
|---|---:|---:|---:|---:|---:|---:|
| Center | 78 | 23 | 17 | 13 | 4 / 2 | 0.0030 |
| −12 voxels | 54 | 14 | 12 | 6 | 3 / 1 | 0.3307 |
| +12 voxels | 60 | 17 | 11 | 11 | 1 / 1 | 0.1640 |
| Constant | 48.5 | 13.5 | 10 | 7.5 | 1 / 1 | 1 |

All fifteen 352 × 352 windows fit. We sampled all 3,811,834 requested chart positions from 444 native CT blocks in 960 Argus calls. The centered view won the three-way comparison on 8 signs, the −12 control on 3, and the +12 control on 4. Total pair counts include between-line comparisons. A tie earns half a point. The pairs reuse the same 15 signs. The one-sided permutation test shuffles labels among signs 10,000 times and includes the observed assignment.

The five simulated marks locate a sheet. Scoring still uses the two published lines and the reference position of every sign. No box size is used to size a window. The evaluator is frozen, but visual annotation involved other ink maps from this scan. This measures association with known shapes in a second part of one scroll. It cannot establish independent transcription.

### Run the two reading tests

After both geometry tests, follow the [full CT setup](ribbon-order.md#how-to-complete-the-scan) with separate caches and outputs. The order search uses the exact same locations as the original test. The `scan-ordinal` option changes only the accepted graph digest. The lower chart has its own CT footprint.

```sh
python3 -m recto.winding.ribbon_complete work work/ordinal.npy upper-ordinal-cache --fetch --weights cache/argus-v3.pth --output full-ordinal.npz
python3 -m recto.winding.ribbon_square wsm-data work full-ordinal.npz judge/icdar_train.py judge --chart ordinal
python3 -m recto.winding.ribbon_order scan-ordinal full-ordinal.npz judge/icdar_train.py judge ord-fields.npz
python3 -m recto.winding.ribbon_order score wsm-data/boxes.json ord-fields.npz
python3 -m recto.winding.ribbon_complete low low/ordinal.npy lower-ordinal-cache --fetch --weights cache/argus-v3.pth --output lower.npz
python3 -m recto.winding.ribbon_square wsm-data low lower.npz judge/icdar_train.py judge --chart lower
```

## Inputs and terms

Source volumes from [the Vesuvius Challenge](https://scrollprize.org/data), PHerc. 846B, under [CC BY-NC 4.0](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/LICENSE.txt). The reference comes from [David de Meij's published page](sign-846b.md). All derived measurements here use those terms. The source code is MIT. Cache files, meshes and sign identities remain local.
