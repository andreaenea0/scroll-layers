# From an oriented mark to a point on PHerc. 846B

Can a person get a useful view by pointing near a sign, without tracing a surface, outlining a box or choosing the local tangents? Test the [oriented patch method](sign-patch.md) on another published page, then remove those inputs one at a time. This test precedes reconstruction and sign scoring on this page with this method.

Use [David de Meij's WSM v3 release](https://github.com/daviddemeij/pherc0846b-wsmv3-herculabels/tree/537e19ab9586906bb44f9ac8c700082f15c91a6b) under its [CC BY-NC 4.0 terms](https://github.com/daviddemeij/pherc0846b-wsmv3-herculabels/blob/537e19ab9586906bb44f9ac8c700082f15c91a6b/LICENSE). This is separate from the Koenders source excluded in our first test. The mesh is derived from CT. The hand annotations were made using Studio and Reader v3 maps. Credit David de Meij, Brian Koenders, the Vesuvius Papyrology Team and Vincent Lemonnier, [HercuLabels](https://github.com/dreamskid/herculabels), the Vesuvius Challenge and [the data and model authors](../../DATA_SOURCES.md).

We used this same page for [Scout](scout-results.md) with the full mesh and known positions. We have checked the box dimensions and approximate local directions and seen geometry errors on part of the five-scroll development set. The test is a transfer of an algorithm to a different annotation source, **not an unseen scroll**. No weights are fitted here.

## Targets

Use all 47 signs marked sure in `boxes.json`, with 987 pairs of different identities. Report the 20 attributed to Koenders and the Vesuvius Papyrology Team separately. The rest include preliminary interpretations and are not all confirmed. Keep the 20 uncertain signs out of identity scoring. Give every case the same [O5 classifier, normalization and within-canvas permutation test](ink-signs.md#one-frozen-judge). No language model or guess from a neighboring letter.

## Comparisons

1. **Oriented mark.** Give the same [five local samples](patch_marks.py) per known sign, a down and right orientation and physical extent. Fit the curved and tangent methods unchanged. Include a featureless control with the same aspect ratios. Require curved pair assignment above 70%, one-sided permutation p below 0.05, and a higher score than each control. Require at least 14/47 correct as first choice among 24 and more than the tangent plane. Repeat the two four-voxel displacements.
2. **Point only.** Round each center to an integer native XYZ. Do not pass the box dimensions, true tangents, mask or surface to reconstruction or to the classifier. Use the same fixed **448 × 448** voxel view on every point. Supply just the acquisition and one global page convention. Down is towards decreasing Z on this page. Estimate the local normal from the CT gradient tensor near the point and choose its sign pointing towards the scan's central axis. Project down into the tangent plane. This assumption can fail in folds. Apply the same two solvers and reader to these inputs.
3. **Separate decision for the point test.** Require the curved score above 60% with one-sided p below 0.05, above the square tangent control and at least 10 first choices correct, more than the tangent. Count every failure as a constant image. Report both tests even if they fail. Include an identical square centered on the same position with the reference tangent as a diagnostic.
4. **Known surface.** Reuse the published mesh and frozen Argus reader as a reference. Also give the classifier the hand-traced ink masks. These controls know the display boxes. Neither control is a human reading test.

The locations are selected by prior readers. A point centered on a known letter reveals valuable information in itself. Nearby letters may enter a square and larger signs may be cut. These tests cannot establish automatic discovery, independent decipherment or the accuracy of new interpretations. No predictions for individual letters or images from this page will be distributed.

## Reproduce

Use the [sign setup](sign-patch.md#run-the-comparison), including Argus v3, the verified O5 script and the three frozen weights. The [input builder](transfer_846b.py) verifies six files at the revision above. The only output supplied to the point run is `points.json`. To enforce that separation, copy it to a fresh directory. It contains only integer ZYX locations in a fixed order. The oriented run reads a different file. Neither run needs identities.

```sh
python3 -m recto.winding.transfer_846b wsm-data marks-846 --fetch
mkdir points-only
cp marks-846/points.json points-only/
python3 -m recto.winding.transfer_run points-only views-846 --mode points \
    --ct-cache native-ct --weights cache/argus-v3.pth --fetch
python3 -m recto.winding.transfer_run marks-846 views-846 --mode oriented \
    --ct-cache native-ct --weights cache/argus-v3.pth --fetch
python3 -m recto.winding.transfer_score wsm-data judge/icdar_train.py judge \
    --threads 1 --predictions views-846
```

[Rendering](transfer_run.py) accepts a local cache of public CT blocks. Storage can run to several gigabytes. The measurement run prefetched blocks in bounded memory with the same trilinear sampler. Its point pass opened only `points.json` from the directory with both files. Use a fresh predictions folder after any change. An interrupted run with identical inputs can resume.

For the two controls make `page.npz` with the [first two Scout commands](scout.md#replay-the-search) on this same WSM surface. Keep the original display order and full page. Use the same frozen Argus checkpoint as above.

```sh
python3 -m recto.winding.transfer_score wsm-data judge/icdar_train.py judge \
    --threads 1 --controls page.npz
```

The [aggregate evaluator](transfer_score.py) reads positions and identities only at scoring time. Display boxes include neighboring material in places. The comparison with a hand mask measures the judge's ability to recognize these drawings and cannot validate the original interpretations.
