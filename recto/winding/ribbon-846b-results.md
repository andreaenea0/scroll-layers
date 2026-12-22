# Five marks between two lines on PHerc. 846B

[Fixed test](https://github.com/andreaenea0/scroll-layers/blob/bb0de82074dcd86401824ddf6614a808100c73e1/recto/winding/ribbon-846b.md) · [Raw counts](ribbon-846b-results.json) · [Source and credits](sign-846b.md)

A continuous chart fitted from **five points on a single cross section** retains some sign information on both sides. One control also exposed a problem. The silhouette of the area where we had full CT support carried an unexpected amount of information in this small sample.

## Results

The model had no boxes or labels. It estimated one depth field on a 1,088 × 3,584 voxel rectangle from quarter-resolution CT. After flattening it ran Argus v3 on native CT. The evaluator located 16 known signs on the two lines and tested which of two distinct identities goes in which box. A tie is half a win. O5 also chose one of the 24 Greek letters for each box.

| View | Correct assignments | First choices | Permutation p | Koenders subset | Line 2 | Line 3 |
|---|---:|---:|---:|---:|---:|---:|
| Fitted chart | **81/106** | 4/16 | 0.0072 | 36/50 | 14/22 | 24/26 |
| −12 voxels | 50/106 | 2/16 | 0.6190 | 20/50 | 3/22 | 16/26 |
| +12 voxels | 68/106 | 2/16 | 0.1172 | 34/50 | 12/22 | 17/26 |
| Constant gray | 58.5/106 | 2/16 | 0.3248 | 24.5/50 | 8/22 | 17/26 |
| Argus on published mesh | 92/106 | 4/16 | 0.0001 | 42/50 | 17/22 | 24/26 |
| Published hand mask | 106/106 | 11/16 | 0.0001 | 50/50 | 22/22 | 26/26 |

All planned thresholds passed. P values test a shuffle of the labels on this one canvas, with 10,000 permutations. The pairs reuse the same 16 signs. The two rows were chosen using public annotations. We knew the full-mesh result and optimized geometry for this area.

### The coverage problem

All three depths have identical CT support, 3,435,498 of 4,175,457 sites. The [evaluator](ribbon_score.py) discards the reference depth but uses its in-plane coordinates for every pixel of a published box. Across the 16 boxes, 170,705 of 217,088 resampled pixels were available. Missing values are replaced by the median of the observed pixels in each box. The least covered sign retained **6.1%** of its pixels and three retained under half.

[Extra checks after seeing the results](ribbon_extra.py) gave the following.

* Passing **just the binary footprint of valid samples** to O5 scored **79/106** and 3/16 first choices (p = 0.0141). We did not show that mask to the reader. Still, the score for this control is too close to 81/106 to attribute the whole effect to ink. This may also reflect the small sample and coincidence.
* Restricting both views to their common support gave 81/106 for the estimated chart versus 98/106 on the published mesh. Matching the count of correct first choices hides a real gap.
* Using just a projected center and an axis-aligned copy of the published rectangle gave 84/106 against 51 and 66 for displaced views. This removes the per-pixel reference warp, while box shape and missing data remain.

We can demonstrate sensitivity to depth. We cannot infer a transcription, an unbroken run of letters or a general success rate from this test.

### Sensitivity to the support of the reference grid

The original projection can interpolate a coordinate from both real XYZ knots and a missing corner. We [repeated the variable-box evaluation](ribbon_support.py) with a stricter support rule. Interpolate the binary validity grid with the same weights and require at least 0.9999999. All 235 center and tangent samples across the 47 signs passed. Of 5,149 discarded box pixels only **six** previously had a finite chart value. This leaves 170,699.

The [new measurements](ribbon-support.json) still give **81/106** for the center and 4/16 first choices. At −12 the count stayed at 50 and at +12 it moved from 68 to 67. The mask alone moved from 79 to **80/106**. This reinforces the concern about shape cues. For evidence with complete square windows see [lines 2, 3, 6 and 7](ribbon-ordinal.md#fixed-downstream-question).

## Geometry

| Stage | Within 4 voxels | At least 160 from mark row | Median absolute error | 90th percentile |
|---|---:|---:|---:|---:|
| Spline through marks | 7,576/155,123 | 3,980/107,795 | 38.53 | 90.33 |
| Integrated profile shifts | 63,803/155,123 | 42,125/107,795 | 5.02 | 12.61 |
| Signed edge refinement | **107,113/155,123** | **74,744/107,795** | **2.11** | 11.40 |

Errors are along the chart's depth axis in native voxels. The four-voxel fraction is 92.5% in the fourth eighth of the chart and only 41.2% in the first. About 3.4% of errors are at least 24 voxels. The [metric flattening](ribbon_flat.py) had median absolute edge-length distortion 0.42% and 95th percentile 1.48%. All 8,192 inverse-map checks round-tripped within 0.000001 voxel. These numerical checks address map consistency only.

### Apply the graph to another volume

Supply a rectangular uint8 ZYX array sampled every four voxels, its native origin at sample [0,0,0], and a camera dictionary. The target needs to be a graph over the camera plane in this region. Choose the sign of depth carefully. The refinement favors a falling edge toward increasing depth. The quarter-scale array should contain the entire search range with margin. The sampler extends its last value outside that array.

```python
from recto.winding.ribbon_graph import fit, Frame
from recto.winding.ribbon_flat import Map

# cfg has native ZYX center and marks, three orthonormal axes in row,
# column and depth order, and 2D bounds lo and hi with extents divisible by 8.
fit_result = fit(ct, origin, 4, cfg)
frame = Frame(cfg, 4)
vertices_zyx = frame.mesh(fit_result["graph"])
chart = Map(frame, fit_result["graph"])
points, normals, valid = chart.at(pixels_yx)
```

[Graph implementation](ribbon_graph.py). The scan loader and reference builder below are specific to this experiment.

### Reproduce the two lines

From a repository checkout use the [sign setup](sign-patch.md#run-the-comparison) and the [WSM v3 input and full-page control](sign-846b.md#reproduce). The raw CT cache commands use the public Vesuvius S3 bucket. Keep the labels and reference outside the working folder. Start with new cache directories. These commands do not distribute images, predicted letters or meshes.

```sh
python3 -m recto.winding.ribbon_846b wsm-data reference
mkdir work
cp reference/mid5.json work/
python3 -m recto.winding.ribbon_scan work coarse-cache
python3 -m recto.winding.ribbon_scan work band-cache --native
python3 -m recto.winding.ribbon_read work band-cache cache/argus-v3.pth two-lines.npz
python3 -m recto.winding.ribbon_score wsm-data reference work two-lines.npz page.npz judge/icdar_train.py judge
python3 -m recto.winding.ribbon_extra wsm-data work two-lines.npz page.npz judge/icdar_train.py judge
python3 -m recto.winding.ribbon_support wsm-data work two-lines.npz judge/icdar_train.py judge
```

The [input builder](ribbon_846b.py) reads only the verified XYZ files, giving the mark file and a separate geometric reference. The [scan loader](ribbon_scan.py) reads 96 quarter-scale and 486 native blocks (1,164 MiB raw total). An intermediate 64.88% coverage graph sets the native cache addresses. The [reader](ribbon_read.py) ran 1,008 calls over 168 overlapping tiles, including both viewing directions and two depth controls, in 1,057 seconds on one CPU reader thread after staging. We reproduced the fitted graph exactly and ran the aggregate scoring again with the same counts. Hardware, library versions and floating-point differences can affect the result.

## Follow-up fixed before scoring full support

Fetch the missing native samples over the same graph for all three depths. Score a **352 × 352 native-pixel square** around the projected center of every known sign. Use the same row and column directions everywhere and the same 128 × 128 sampling grid. No per-sign dimensions, rotation, dilation, intensity mask or omissions. Require all pixels of all 16 squares to be present in all three views. Use all 106 pairs, the same p < 0.05, over 70%, at least four first choices and better pair accuracy than each displacement and a constant square. If full coverage is impossible, report the failure. This is a follow-up on the same development page.

Data and annotations © their respective contributors, [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). [Source, attribution, reader and judge limitations](ribbon-846b.md). The MIT license covers the original code here.
