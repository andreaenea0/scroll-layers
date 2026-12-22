# A sheet proposal from one mark in a fixed view

One click at the center of the [two-line PHerc. 846B rectangle](ribbon-846b.md) produces a **273 × 897 editable TIFXYZ** on one CPU thread from quarter-resolution CT. This calculation uses no mesh, M7 predictions, ink model or text. The user must specify a view that can represent the sheet as a height graph. The view here is known in advance. We chose the extent and direction using published locations.

[Solver](ribbon_click.py) · [Evaluation](ribbon_click_score.py) · [Upper rectangle counts](ribbon-click-top.json) · [Comparison using M7 and five marks](ribbon-ordinal.md)

## Why it works

The layer above or below a contact can be clearer than the target. Delay the search for the specific surface. First estimate the relative motion of a deep stack on two lateral grids, approximately 12 and 15 voxels apart. Integrate the shifts across the whole rectangle with more weight on matching profiles. Pin the result to the one known point. Then alternate shallow profile alignment with a search for a signed CT intensity edge. This constrains drift over longer distances and recovers detail where the CT separates the layers.

## Development result

We optimized the procedure on this rectangle. The mark is native XYZ (3669, 3363, 6654), rounded from the published surface. The two one-mark fits below have identical inputs. The first is the [original CT estimator](ribbon_graph.py) with only the center mark. All rows include all 155,123 public reference vertices inside the view and measure depth error along the camera axis in native voxels.

| Upper rectangle | Within 4 | Within 4 far from the section | Error ≥9 | Median | 90th percentile |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original, one mark | 45.44% | 47.68% | 45.54% | 6.09 | 34.02 |
| Stack transport, one mark | **77.02%** | **75.60%** | **5.80%** | **1.83** | **6.98** |
| Original, five marks | 69.05% | 69.34% | 13.85% | 2.11 | 11.40 |
| Five marks plus M7 correction | 89.43% | 89.87% | 1.79% | 1.35 | 4.11 |

Far means at least 160 native voxels away from the transverse section. The one-mark update recovered 52,628 vertices but displaced 3,637 that were already within tolerance. The largest error still reached **34.05 voxels**. An earlier variant that committed to the local edge sooner reached 75.84%. The present fit took 10.79 seconds on one CPU thread after loading CT. The estimate and original baseline were each reproduced byte for byte.

Even without opposing triangles a proposal can silently move to a neighboring sheet. Check the outside edges and contacts in CT before tracing from them. The 244,881 exported positions describe a proposal. They do not measure newly unrolled area. We have not tested whether this one-point graph preserves text.

## Run

Use the [project setup](ribbon-846b-results.md#reproduce-the-two-lines) with NumPy, SciPy, tifffile and OpenCV. The preset command downloads the public CT blocks it needs. Supply a new destination. The cache may be shared across the two runs.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -m recto.winding.ribbon_click first ct-cache --baseline
python3 -m recto.winding.ribbon_click second ct-cache --lower --baseline
```

Open `sheet.tifxyz` in the matching native volume (20250804142305). Also saved are the camera and native depth array `one.npy`. Omit `--baseline` for routine tracing. To apply this to another view, call `ribbon_click.estimate(ct, origin_zyx, 4, cfg)`. Use a ZYX uint8 L2 array with the native center coordinate of its first sample, orthonormal camera rows (down, right, depth), limits divisible by eight and a single ZYX point. For an example see `ribbon_click.setup(False)`. Keep room in the CT for the depth search, up to 104 native voxels on either side of the estimate. Cropping through that band can distort the answer. The method is experimental on other scales or polarities.

To score, first create `reference` and `ref-low` with the [upper](ribbon-846b-results.md#reproduce-the-two-lines) and [lower](ribbon-ordinal.md#reproduce-the-depth-test) mark extractors. The fit itself does not read those files.

```sh
python3 -m recto.winding.ribbon_click_score reference first
python3 -m recto.winding.ribbon_click_score ref-low second --lower
```

## Transfer result on the sharper bend

**The lower test failed.** With the [settings fixed in advance](https://github.com/andreaenea0/scroll-layers/blob/68fdb0bca002e7f560d370bd6e33b485eaa431b1/recto/winding/ribbon-click.md#transfer-decision-before-the-lower-one-mark-fit), within-four coverage rose from **31.70% to 40.98%**. The increase of 9.28 percentage points misses the 10-point requirement. The final coverage misses 50%. Of 161,812 reference vertices the method recovered 22,126 but lost 7,103, ending at 66,314. [All counts](ribbon-click-lower.json).

| Lower rectangle | Far within 4 | Error ≥9 | Median | 90th percentile | Worst |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original, one mark | 32.09% | 61.42% | 20.64 | 158.80 | 538.15 |
| Stack transport, one mark | 37.14% | 46.82% | 7.32 | 71.15 | 539.85 |

A spatial check after scoring shows two different problems. A single projected column can meet more than one part of the sheet near one edge, and the graph also drifts where the projection looks simple. Across the first three of 16 equal column ranges the median signed errors were approximately +50, +52 and +25 voxels. One mark cannot be relied on here. Keep this failure in any downstream comparison.

[Follow-up using CT to detect a fracture](ribbon-fault.md). Disabling comparisons across a candidate crack improved the fit on this same lower chart. The initial result above remains the transfer test.

## Transfer decision before the lower one-mark fit

Use the exact same algorithm on the lower rectangle from the [five-point test](ribbon-ordinal.md). Keep only its central mark, XYZ (3585, 3688, 4351), and the previously fixed camera. Evaluate all 161,812 vertices, including any foldbacks. Require at least **50% within four**, at least **ten percentage points** improvement over the original single-mark CT estimator, improvement in the far subset and a reduction in errors ≥9. We know the extent, reference shape and anchor positions of this area. The five-point experiment is separate. This within-scan test does not establish transfer to other scrolls.

[Source and credit](ribbon-846b.md) to the Vesuvius Challenge contributors, Angelotti et al. and David de Meij. Input and measurements under [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). New code MIT.
