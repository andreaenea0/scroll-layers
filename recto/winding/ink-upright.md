# Reading oblique VC3D surfaces directly from native CT

[Villa PR 2664](https://github.com/ScrollPrize/villa/pull/2664) reports that rotating a grown surface so Z increases down the page improves flat ink inference. The implementation uses one angle and interpolates an already rendered stack. Can we recover more signal where the angle or the physical distances change across the chart?

We have acquired [Uri Kartoun's three published GrowPatch grids](https://github.com/kartoun/vesuvius-first-letters-pipeline/tree/61afa563d1d221caf340a1612fe7a288cbf773d2/public_surfaces/PHerc0211), checked their Git blob IDs and examined their angles and approximate overlap with a previous PHerc. 211 strip. We know the reported PR results and have used the reference maps in earlier work. This comparison is specified before running a reader on these grids here.

## Fixed inputs

* PHerc. 211, volume 20250821151803, pitch 9.362 µm, original 20-voxel grid spacing. Use the fixed [CT block footprint](folio_inputs.py) of the strip, with a mask outside the available CT. It was chosen using earlier geometry. Use all three published grids unchanged. No growing, retraining or selection of signs.
* Use the [Reader V3 weights and normalization](ink_reader_v3.py) for every comparison. The normal is the cross product of increasing column and increasing row at the nearest knot, reversed as in the PR render. Use the middle 17 channels after direction selection from a virtual 28-plane stack with half-integer offsets. Reverse on s1 and forward on s2 and s3, following the original directions. No other flip or rotation averaging.
* Use 6 × 6 knot blocks anchored to multiples of six in each input grid. Score in 288 × 288 pixel windows centered on the middle of the block. Sample the resulting scores back onto the original canvas. A missing prediction counts as zero. Use the same input sites and masks for evaluation.
* Controls are (1) the original orientation, (2) bilinearly rotating the rendered stack through the reported global angles −135°, +158°, +161° respectively, (3) direct trilinear CT rendering at those global angles, and (4) direct rendering after local rotation without a metric correction. Keep the mapping centered on each patch. This is a new controlled test of the idea in the PR. Its original seed42, inference tiling and POS_mean composite differ from this setup.
* Primary method. Take the local median metric from the two XYZ derivatives of the grid and the median two-component Z gradient. Use an inverse square root of the metric to approximate equal physical distances per output pixel. Limit its two scale factors to [0.75, 1.33]. Rotate in those coordinates to make Z increase downwards. Fall back to the global orientation where derivatives are unavailable. Sample the native CT once. Reuse the same chart positions, normal convention and half-voxel support as the controls.

## Reference and decision

Take every interior knot with a valid 3 × 3 neighborhood between native Z 8608 and 9024 in the [available CT footprint](folio_inputs.py), including a 16-voxel native margin for the sampling profile. Find the nearest knot of the [reference mesh](folio_211.py) and solve locally for the closest point on its bilinear grid. Keep distances **at most three** voxels with a valid enclosing cell. Do not select points by detector output or reference ink. Use the same list on all methods.

Sample the earlier three public maps, Argus v3, Reader V4 and hybrid seed43 step 20000, using the reference UV coordinates at 20 pixels per knot with a half-pixel origin. Compare Pearson correlations after Gaussian smoothing at six pixels on each original canvas. Report reconstruction angle, matched counts, per-map scores and every surface, with a constant score counted as zero. The primary metric averages across the three reference models then equally across the three surfaces. Require a larger mean than the original and the bilinearly rotated stack, and improvement over that rotation on at least two of the three surfaces. To credit local metric compensation require a higher mean than both direct rotation controls.

These are three reconstructions from overlapping material on **one scroll**. Agreement with model maps does not establish human readability or newly found writing. No external ink labels enter inference. No image, decoded text or reconstructed geometry is published.

[Data attribution](../../DATA_SOURCES.md) · [Open data and citation](https://github.com/ScrollPrize/open-data/blob/f4d8ec2b895b10cf8535bd6504375b552ff5484a/README.md#citation). CT and derived measurements CC BY-NC 4.0, Angelotti et al. and the Vesuvius Challenge contributors. Published GrowPatch surfaces and rotation comparison by Uri Kartoun. Original code MIT.

## Try a crop of a GrowPatch surface

Start at the repository root with [the CPU environment](hunt-demo.md#install) and a native uint8 scan. Give the XYZ surface and its matching CT in the same acquisition at native level 0. This release expects square grid spacing of 20 voxels. It writes the prediction back into the original flat canvas coordinates. A crop is **row, column, height, width** in rendered pixels. For example, on a segment with a valid interior in this region, run

```sh
python3 -m recto.winding.ink_upright scan.zarr/0 segment.tifxyz review \
    --crop 1920 1920 480 480 --direction forward --cache cache --fetch
```

Open `review/ink.tif` with `review/valid.tif`. Pixels with zero support are placeholders. `sampling.json` records the origin, the CT hashes and the local transforms. Replace the crop and direction for your own surface. The two directions correspond to the **flipped normal** render. They are a choice of face and are independent of in-plane orientation. Do not mix surface coordinates and a rescaled scan.

After the first run, leave out `--fetch` to use only cached inputs. Local scans need all requested blocks. An `--angle` in degrees supplies the fallback for places with too few valid neighbors. Use the sign convention of `scipy.ndimage.rotate`. The default rule is `metric`. Other options are `--rule raw`, `--rule rotated`, `--rule global` and `--rule local`. For the two global controls specify the angle explicitly. The direct reader interpolates inside the original chart and samples CT along the original normal. A local change of coordinates cannot repair a jump to another winding. Check masks, sides and seams in the output.

## Reproduce the three comparisons

Use the CPU setup with OpenCV installed. The [testbed](ink_upright_testbed.py) retrieves the original grids from the pinned public commit, checks the CT digest over all 468 native blocks and verifies the mesh and map files. Keep this cache separate from full local scans.

```sh
python3 -m unittest recto.winding.test_upright
python3 -m recto.winding.ink_upright_testbed grow-test --cache cache --fetch
```

Allow about 1 GB for the CT blocks plus reader, grids and maps. Supply `--surface 1` for just the first grid. The fixed comparison has 1,617, 1,453 and 1,454 matched sites respectively, split across 75, 63 and 62 windows. At each site the test measures agreement with the *same* three published CT model outputs. These points count multiple observations of overlapping papyrus. Results and sampling angles go in `grow-test/s1/metrics.json` and the corresponding folders for s2 and s3. Use a new destination when changing software or inputs.

[Native sampler](ink_upright.py) · [Synthetic checks](test_upright.py) · [Earlier sampler compatibility study](render-compat.md)
