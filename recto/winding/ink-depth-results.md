# PHerc. 841: ranking ink against nearby blank papyrus

**Ink Cube ranked the ink location higher in 81.48% of comparisons at about 0.19 mm**, averaged over three meshes. The strongest of the seven published settings reached **62.66%**. The centered band AUC rose from a best reference of **0.67307** to **0.85724**. Both [criteria fixed before this run](https://github.com/andreaenea0/scroll-layers/blob/df3df216ce0e46e8b37c60db95a9bdf297dc0224/recto/winding/ink-depth.md) passed. This measures a detector on one previously studied patch. The three meshes overlap.

[Run it](ink-depth.md#reproduce) · [Unmodified external scorer](https://github.com/loganspitler-oss/ink-depth-check/blob/79e2d7d865706bae8e18ef80bb6cbc4fe40121e4/score.py) · [Full result JSON](ink-depth-841.json) · [Predictor and adapter](ink_depth.py) · [Three-scroll comparison including a loss](ink-panels-results.md)

## Centered band and two depth controls

The [independent test by loganspitler-oss](https://github.com/loganspitler-oss/ink-depth-check/blob/79e2d7d865706bae8e18ef80bb6cbc4fe40121e4/README.md) measures pair rankings at separations of 4, 8, 16 and 32 grid steps. Each positive–negative pair earns one for correct order, half for a tie, zero otherwise. The table gives equal weight to each mesh. The centered score is the largest response at offsets −4 through +4 voxels. The two controls shift this band by nine voxels in either direction and use the same labels.

Method | Window side | AUC | 0.19 mm | 0.38 mm | 0.77 mm | 1.54 mm | −9 AUC | +9 AUC
---|---:|---:|---:|---:|---:|---:|---:|---:
[stos-distill seed 0](https://github.com/loganspitler-oss/ink-depth-check/blob/79e2d7d865706bae8e18ef80bb6cbc4fe40121e4/results/distill.json) | 128 | 0.67181 | 0.62658 | 0.63245 | 0.63988 | 0.68631 | 0.65533 | 0.59146
[FT2](https://github.com/loganspitler-oss/ink-depth-check/blob/79e2d7d865706bae8e18ef80bb6cbc4fe40121e4/results/ft2.json) | 128 | 0.54417 | 0.54261 | 0.56036 | 0.54007 | 0.56153 | 0.52391 | 0.53580
[Lift9 v8b](https://github.com/loganspitler-oss/ink-depth-check/blob/79e2d7d865706bae8e18ef80bb6cbc4fe40121e4/results/lift9.json) | 128 | 0.56497 | 0.53287 | 0.54484 | 0.54327 | 0.58420 | 0.55485 | 0.52567
[STOS](https://github.com/loganspitler-oss/ink-depth-check/blob/79e2d7d865706bae8e18ef80bb6cbc4fe40121e4/results/stos.json) | 128 | 0.54565 | 0.54103 | 0.55820 | 0.54076 | 0.56991 | 0.53063 | 0.54146
[stos-distill seed 0](https://github.com/loganspitler-oss/ink-depth-check/blob/79e2d7d865706bae8e18ef80bb6cbc4fe40121e4/results/wide/distill.json) | 256 | 0.67307 | 0.59115 | 0.62021 | 0.62831 | 0.69380 | 0.65688 | 0.60988
[Lift9 v8b](https://github.com/loganspitler-oss/ink-depth-check/blob/79e2d7d865706bae8e18ef80bb6cbc4fe40121e4/results/wide/lift9.json) | 256 | 0.58197 | 0.53641 | 0.55018 | 0.56522 | 0.60312 | 0.57062 | 0.54224
[STOS](https://github.com/loganspitler-oss/ink-depth-check/blob/79e2d7d865706bae8e18ef80bb6cbc4fe40121e4/results/wide/stos.json) | 256 | 0.54492 | 0.55147 | 0.56504 | 0.56467 | 0.59150 | 0.53028 | 0.52944
**Ink Cube, axis-free** | 256 | 0.85724 | 0.81482 | 0.83267 | 0.83631 | 0.86488 | 0.72466 | 0.78507

All seven reference rows are reported by the benchmark author. FT2 is an unpublished checkpoint with public measurements. The best setting for local ranking differs from the best for AUC. The new method also exceeds all seven **on each of the three individual meshes** for centered AUC and each of the four distances. This compares complete pipelines with different models, window sizes and blending.

## A stronger comparison with another raw CT predictor

[ViewsEngineer’s ink3d](https://github.com/yuichi916/vesuvius-ink3d/blob/770107e72c785aa202f92a31e0ed4d9a7c7f85fc/RESULTS.md) also fits local surfaces in the crop and runs a frozen reader. Its submitted 256³ default reports **0.8257** centered AUC using maximum ±4. Its two 224³ development configurations report **0.8277** and **0.8285**. Ink Cube scores **0.8572**. The difference from the strongest of these three reports is **0.0287**. The seven settings above are only the published ink-depth-check comparison set.

This is a **cross-report comparison** on the six tiles of Villa PR 2877. We matched the segment counts and ink counts in the [default results CSV](https://github.com/yuichi916/vesuvius-ink3d/blob/770107e72c785aa202f92a31e0ed4d9a7c7f85fc/results/default_v3_256.csv). We do not have a byte-level coordinate match against that project or a fresh run of its detector. The readers, local surface generation, output encoding and interpolation differ. ink3d uses Reader V3 by default and Ink Cube uses Argus v3.

[With the same Reader V3 checkpoint as ink3d](ink-depth-v3-results.md), Ink Cube scored 0.85371 centered AUC. The comparison remains across reports.

### Additional depth summaries

After completing the fixed test, we evaluated the other five summaries in that CSV on the same saved Ink Cube profiles. Each pair is **ink3d default / Ink Cube**, first by mesh, then the equal-mesh mean. The columns use the ink3d segment order. ink3d normalizes its weighted averages by valid support. We average all the sampled Ink Cube scores, including zeros. **ink3d leads on w00 for all four weighted or uniform averages**, while Ink Cube leads on the other two meshes. The largest observed advantage is on …52405. The archived ink3d variants report 0.8380 and 0.8400 for valid mean ±3.

Summary | w00 | …52896 | …52405 | Mean
---|---:|---:|---:|---:
Peak ±2 | 0.87050 / 0.87443 | 0.87036 / 0.88853 | 0.75202 / 0.82603 | 0.83096 / 0.86299
Mean ±2 | 0.87695 / 0.87467 | 0.87148 / 0.89088 | 0.75340 / 0.82852 | 0.83394 / 0.86469
Mean ±3 | 0.87773 / 0.87627 | 0.87152 / 0.89040 | 0.75376 / 0.83084 | 0.83434 / 0.86584
Mean ±4 | 0.87747 / 0.87744 | 0.87075 / 0.88944 | 0.75328 / 0.83270 | 0.83383 / 0.86653
Gaussian σ 2, ±4 | 0.87740 / 0.87595 | 0.87147 / 0.89063 | 0.75356 / 0.83016 | 0.83414 / 0.86558

These are descriptive follow-ups to an existing result. We retain maximum ±4 as the main endpoint. To reproduce the additional values after the [fixed run](ink-depth.md#reproduce), execute `python3 -m recto.winding.ink_depth_extra trial-841`. [Source](ink_depth_extra.py) · [Unrounded measurements](ink-depth-extra.json) · [ink3d benchmark code](https://github.com/yuichi916/vesuvius-ink3d/blob/770107e72c785aa202f92a31e0ed4d9a7c7f85fc/benchmark.py)

## What was measured

Inference takes a 256³ uint8 CT block, infers local sheets and applies the frozen Argus v3 reader from both sides. No scan axis, mesh, marks or labels go into the field predictor. The evaluation uses public geometry to choose which blocks to process and where to sample the field. The mesh is needed to evaluate this test.

- All three coordinate hashes, three index-and-label hashes, position counts and pair counts matched **each** reference JSON. There are 60,213 positions, 16,041 positives, 11,286 near pairs and 1,625,751 depth probes. The nearest-pair result is a mean of three fractions. Pairs share points.
- The default bfloat16 run processed 171 overlapping blocks, 3,948,853 samples including overlaps and 3,860 reader calls. Total recorded crop time was 1,840 seconds on CPU, excluding setup and gaps between batches. The same model and precision were used throughout.
- The [Argus v3 author](https://github.com/ruiconte/ink-swarm/blob/0adb666f1f6d079c74b36a5440538e144258cd18/README.md#L63-L92) reports excluding PHerc. 841 and 1447 from training and selection. Its published checkpoint digest matches our file. The provenance of the supervision and validation masks is a separate issue. The [open question in Villa](https://github.com/ScrollPrize/villa/issues/3057) covers both auto-grown meshes here and labels on 9B and 500P2. We have no evidence that human validation was independent of all model predictions. The reported counts use the published supervision and validation intersection. The PR proposes a comparison.
- The earlier [axis-based method](ink-841.md) used the same patch. We had seen these labels and used w00 in development. The reference checkpoint results were already public. The [three-scroll trial](ink-panels-results.md) also contains PHerc. 841. These tests are complementary views of overlapping data. They cannot establish accuracy on unseen scrolls or rule out training overlap.
- The point AUC peaks at offset zero in the mean, but the neighboring depths still have substantial signal. A displaced band is a depth control. It does not show that the detector selected the right physical sheet or that a human can read the marks.

## All three meshes

Mesh | Positions | Ink | Pairs at 4 | At 8 | At 16 | At 32
---|---:|---:|---:|---:|---:|---:
w00 | 30905 | 7432 | 5237 | 9817 | 15127 | 16430
…52896 | 18750 | 6114 | 4272 | 8027 | 12908 | 11598
…52405 | 10558 | 2495 | 1777 | 3447 | 5936 | 5411

Mesh | Sample | AUC | 0.19 mm | 0.38 mm | 0.77 mm | 1.54 mm
---|---|---:|---:|---:|---:|---:
Mean | point | 0.86241 | 0.80728 | 0.81744 | 0.82659 | 0.87158
Mean | center | 0.85724 | 0.81482 | 0.83267 | 0.83631 | 0.86488
Mean | minus | 0.72466 | 0.70250 | 0.71501 | 0.70909 | 0.72162
Mean | plus | 0.78507 | 0.73460 | 0.75079 | 0.76309 | 0.79541
w00 | point | 0.87115 | 0.83216 | 0.84832 | 0.85159 | 0.87048
w00 | center | 0.87035 | 0.81172 | 0.83885 | 0.85913 | 0.85813
w00 | minus | 0.72517 | 0.70957 | 0.72232 | 0.72790 | 0.71935
w00 | plus | 0.77685 | 0.68322 | 0.70429 | 0.73676 | 0.76792
…52896 | point | 0.89037 | 0.84855 | 0.86508 | 0.88643 | 0.92206
…52896 | center | 0.88208 | 0.86798 | 0.87355 | 0.87976 | 0.92335
…52896 | minus | 0.80813 | 0.73502 | 0.76243 | 0.78432 | 0.86429
…52896 | plus | 0.78198 | 0.78675 | 0.78859 | 0.78618 | 0.81678
…52405 | point | 0.82570 | 0.74114 | 0.73890 | 0.74175 | 0.82221
…52405 | center | 0.81930 | 0.76477 | 0.78561 | 0.77005 | 0.81316
…52405 | minus | 0.64069 | 0.66292 | 0.66028 | 0.61506 | 0.58122
…52405 | plus | 0.79638 | 0.73382 | 0.75950 | 0.76634 | 0.80152

<details>
<summary>Point AUC at every offset in voxels</summary>

Offset | w00 | …52896 | …52405 | Mean
---:|---:|---:|---:|---:
-13 | 0.55538 | 0.62050 | 0.58921 | 0.58836
-12 | 0.57427 | 0.63114 | 0.60011 | 0.60184
-11 | 0.60024 | 0.65302 | 0.61506 | 0.62277
-10 | 0.63054 | 0.68343 | 0.63234 | 0.64877
-9 | 0.66426 | 0.71737 | 0.65083 | 0.67749
-8 | 0.69891 | 0.75395 | 0.67275 | 0.70854
-7 | 0.73291 | 0.79189 | 0.69977 | 0.74152
-6 | 0.76362 | 0.82589 | 0.73083 | 0.77345
-5 | 0.79216 | 0.84837 | 0.76133 | 0.80062
-4 | 0.81705 | 0.86300 | 0.78753 | 0.82253
-3 | 0.83830 | 0.87391 | 0.80752 | 0.83991
-2 | 0.85406 | 0.88297 | 0.82027 | 0.85243
-1 | 0.86511 | 0.88876 | 0.82548 | 0.85978
0 | 0.87115 | 0.89037 | 0.82570 | 0.86241
1 | 0.87438 | 0.88825 | 0.82153 | 0.86139
2 | 0.87367 | 0.88236 | 0.81697 | 0.85767
3 | 0.86709 | 0.87105 | 0.81645 | 0.85153
4 | 0.85640 | 0.85377 | 0.81699 | 0.84239
5 | 0.84087 | 0.82884 | 0.81695 | 0.82888
6 | 0.82180 | 0.79450 | 0.81398 | 0.81009
7 | 0.80138 | 0.75165 | 0.80469 | 0.78591
8 | 0.77682 | 0.70116 | 0.78800 | 0.75533
9 | 0.74832 | 0.63984 | 0.76474 | 0.71763
10 | 0.71837 | 0.57141 | 0.73429 | 0.67469
11 | 0.68496 | 0.51379 | 0.69641 | 0.63172
12 | 0.65036 | 0.47290 | 0.65144 | 0.59157
13 | 0.61933 | 0.45597 | 0.60253 | 0.55928

</details>

## Attribution

Angelotti et al., [*Vesuvius Challenge – CT Scans of Herculaneum Papyri*](https://scrollprize.org/data#how-to-cite), PHerc. 841 contributors, [Villa PR 2877](https://github.com/ScrollPrize/villa/pull/2877), ruiconte for [Argus v3](https://huggingface.co/ruiconte/argus-v3), loganspitler-oss for the [test and measurements](https://github.com/loganspitler-oss/ink-depth-check/blob/79e2d7d865706bae8e18ef80bb6cbc4fe40121e4/SOURCES.md), ScrollPrize for STOS, IKKO-Ohta for stos-distill and andreBurnt for Lift9. Derived measurements are [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). New code is MIT. See [data sources](../../DATA_SOURCES.md).
