# Do strokes on the recovered sheet coincide with published hand traces?

**Both rectangles passed.** The centered reconstruction beat both displaced controls on **29 of 31** signs. Mean credit was **0.80547** on the first rectangle and **0.78198** on the second. The latter falls to **0.41354** if we also require both endpoints to be within four voxels of the reference. Stroke agreement on a projection can conceal substantial errors in depth.

[Decision before the pixel comparison](https://github.com/andreaenea0/scroll-layers/blob/d5dd09d4063bd03cd0e0c035d4935a39ebadc367/recto/winding/ribbon-strokes.md) · [Per-sign counts and digests](ribbon-strokes-results.json) · [Evaluator](ribbon_strokes.py) · [Geometry](ribbon-ordinal.md) · [Sign-order test](ribbon-bracket.md)

## Results

Compare a randomly chosen painted pixel with a randomly chosen unpainted pixel in the same box. Higher detector score on paint earns one, a tie half, and a missing endpoint zero. Average within each sign and give each sign equal weight. The four readings use the reconstructed chart, two independent resamplings of CT 12 voxels to either side, and the published mesh as a diagnostic. The controls use the same positions throughout the chart.

| Sample | Signs | Center | −12 | +12 | Known mesh | Center beats both offsets |
|---|---:|---:|---:|---:|---:|---:|
| Lines 2 and 3 | 16 | **0.80547** | 0.42493 | 0.48508 | 0.80122 | 16 |
| Lines 6 and 7 | 15 | **0.78198** | 0.57490 | 0.54073 | 0.81888 | 13 |
| Both rectangles | 31 | 0.79410 | 0.49749 | 0.51200 | 0.80977 | 29 |
| Koenders / Papyrology Team, upper | 11 | 0.82408 | 0.40987 | 0.47179 | 0.82678 | 11 |
| Koenders / Papyrology Team, lower | 6 | 0.83282 | 0.54447 | 0.51612 | 0.83739 | 6 |

The exceptions are **line 7 positions 2 and 3**. On position 2 the −12 control wins 0.783 to 0.474, and on position 3 it wins 0.701 to 0.672. For the other 29 boxes we also keep the centered result regardless of rank. The known mesh advantage over all 31 is about 0.016, with most of that gap on the lower rectangle. The chart and mesh pipelines differ in tiling and quantization. The small reversal on the upper rectangle cannot establish better surface geometry.

| Check | Lines | Center | −12 | +12 | Known mesh |
|---|---|---:|---:|---:|---:|
| Pairs with valid projections only | 2, 3 | 0.82931 | 0.43827 | 0.50082 | 0.82360 |
| Pairs with valid projections only | 6, 7 | 0.78465 | 0.57694 | 0.54267 | 0.82354 |
| Separation 32 pixels, missed endpoints earn zero | 2, 3 | 0.73062 | 0.47355 | 0.50540 | 0.74544 |
| Separation 32 pixels, missed endpoints earn zero | 6, 7 | 0.70885 | 0.56836 | 0.57211 | 0.74815 |
| Four-voxel gate, missed endpoints earn zero | 2, 3 | 0.71698 | 0.37325 | 0.43216 | — |
| Four-voxel gate, missed endpoints earn zero | 6, 7 | 0.41354 | 0.26064 | 0.26107 | — |
| Only pairs passing the four-voxel gate | 2, 3 | 0.83133 | 0.43265 | 0.49937 | — |
| Only pairs passing the four-voxel gate | 6, 7 | 0.83897 | 0.58622 | 0.54822 | — |

Of 2,196,655 pixel positions counted across the upper boxes, 351,297 are marked, 2,147,822 project onto the chart and 1,983,610 also meet the strict depth limit. The corresponding lower counts are 2,097,176, 369,153, 2,091,531 and 1,366,764. A position in overlapping boxes counts in each. Neither pixel count nor pair count represents independent observations. The traces were drawn with model assistance on a published page. Agreement is evidence of signal at known locations. It does not establish a new reading or the physical identity of the entire surface.

## Reproduce

Use the [846B reference and Scout controls](sign-846b.md) to obtain the original files in `wsm-data` and the known mesh fields in `page.npz`. Follow [the ordinal reconstruction](ribbon-ordinal.md) through the two `ribbon_complete` commands to generate `full-ordinal.npz` and `lower.npz`. The classifier and its weights are unnecessary for this test.

```sh
python3 -m recto.winding.ribbon_strokes ordinal wsm-data page.npz work full-ordinal.npz > upper-strokes.json
python3 -m recto.winding.ribbon_strokes lower wsm-data page.npz low lower.npz > lower-strokes.json
```

The evaluator verifies the geometry digests and three offsets. It maps integer pixel positions at 0.2 grid units per pixel through the source surface, requiring four valid corners. Projection uses the camera rays of the reconstruction and the chart's fitted planar deformation. The known mesh control is sampled on its own pixel grid. The primary metric is AUROC on supported endpoints times the fraction of all positive–unmarked pairs with support. The tests at 32 pixels use horizontal and vertical pairs only. See the [original protocol](https://github.com/andreaenea0/scroll-layers/blob/d5dd09d4063bd03cd0e0c035d4935a39ebadc367/recto/winding/ribbon-strokes.md) for all thresholds.

Credits to David de Meij, Brian Koenders, the Vesuvius Papyrology Team, Vincent Lemonnier, [HercuLabels](https://github.com/dreamskid/herculabels), the Vesuvius Challenge, [ruiconte and the data and model authors](../../DATA_SOURCES.md). Use the [WSM v3 release terms](https://github.com/daviddemeij/pherc0846b-wsmv3-herculabels/blob/537e19ab9586906bb44f9ac8c700082f15c91a6b/LICENSE). Code MIT, numerical derivatives CC BY-NC 4.0. No images, individual predictions, interpreted text or geometry distributed.
