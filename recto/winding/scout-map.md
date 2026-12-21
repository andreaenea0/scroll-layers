# Scout on one public ink map

[Results on PHerc. 343](scout-map-results.md)

Can a reader start from a **saved ink prediction** and choose review windows that land on more published sites than simply opening the brightest areas? This is a separate check from the [two-direction Argus experiment](scout-343.md). It works with a single Reader V3 map from [Rapido Focus](https://github.com/nerln/rapido/blob/cb52f40cc8d666db0f8efe3a3fde43d17b756fa5/mesh/FOCUS.md) on PHerc. 343. No guide points, opposed prediction or new model run are required.

## Make a queue

Use Node 22 or later. Download [the two original TIFFs as a ZIP](https://github.com/nerln/rapido/raw/cb52f40cc8d666db0f8efe3a3fde43d17b756fa5/evidence/focus/references/343.zip). Keep the ZIP intact. From the repository root run

```sh
node recto/winding/scout_map_test.mjs --test
node recto/winding/scout_map_test.mjs 343.zip --queue bends > windows.csv
```

The CSV gives the center row, center column and side length of each square in the unrotated map. The upper and left edges are inclusive. Start with the first window. For a different method replace `bends` by `intensity`, `dense` or `scout`. For another surface the [module](scout_map.mjs) accepts two flat byte arrays for the prediction (0 through 255) and mask (0 or 1). Pad to multiples of eight on the bottom and right. Check pixel pitch and orientation first.

```js
import {plan, queue} from "./recto/winding/scout_map.mjs";
const job = plan(map, mask, width, height);
const windows = queue(job, "bends").slice(0, job.sizes[2]);
```

## Fixed comparison before scoring

This is a retrospective search on a surface selected for First Letters. The number of sites, coordinate frame, public context and existence of a readable region are already known. We checked the files, sizes, masks and queue construction. Site coordinates are kept out of ranking. This implementation computes and fixes every order before opening the reference file. It reports counts only.

- The source is `343.after.tif`. Ignore the CT values in ranking. Use the center plane `343.ct1.tif` only to mark rendered cells. A 20 × 20 cell counts as rendered if any sample is nonzero. We cross-checked this convention with geometry from the joined 128 × 336 grid. All 27,089 rendered cells and 15,919 unused cells including padding agree with the four-corner and normal-support checks in [Rapido layout](https://github.com/nerln/rapido/blob/cb52f40cc8d666db0f8efe3a3fde43d17b756fa5/mesh/layout.py).
- Use 384 × 384 windows at pitch 32, no overlap, valid centers and at least 50% rendered area in the window. Charge the whole area of every window against the 10,835,600 rendered pixels. Sort by descending score with row then column for ties. Greedily take the first non-overlapping window until the budget runs out.
- **Primary test.** At 20% (14 windows), the new Bends ranking must cover more of the 18 known centers than each of mean intensity, mean squared pooled intensity and the one-map Scout control. Include every published box. Report absolute counts for 5%, 10%, 20% and 40%, the number with half the box covered by one window, center counts at offsets of up to half a pixel per axis at 20%, and 250 random priority orders. Do not select a method or budget after scoring.

Average masked probabilities in 8 × 8 cells to get `p`. The two intensity controls use the window means of `p` or `p²`. Scout with the reverse image set to zero transforms `p` to `p²/(p+0.15)`, smooths at 3.12 cells and applies a saturating response. Bends uses the same transformed input, smooths at 0.95 cells, then measures image-gradient covariance at 3.8 cells. It favors stronger gradients in the weaker of two principal directions and discounts straight ridges. Both methods weight valid support, then use 55% central Gaussian (width 12.96 cells) and 45% window mean. A bend may be a crease or noise. It need not be a sign.

## Score after ranking

For the optional evaluation also download [the public raw-frame reference file](https://github.com/Nieuwlaar/pherc343-first-letters/blob/e8370f1f88a211166056df62ea6fcfffe4a1063e/inputs/concat_w047-w048_R5B2_z9500-11000_letter_boxes.json) as `boxes.json`.

```sh
node recto/winding/scout_map_test.mjs 343.zip boxes.json
```

Counts are pairs of center hits and half-area hits. A center is the midpoint of the two box corners. Random order uses deterministic Fisher-Yates shuffling with xorshift32 starting at 41343. [Code and input checks](scout_map_test.mjs).

Credit Angelotti et al., *Vesuvius Challenge – CT Scans of Herculaneum Papyri*, the Vesuvius Challenge, Nieuwlaar for the joined grid and published boxes, domenicor046 for [Reader V3](https://huggingface.co/domenicor046/reader-v3), and nerln for [the rendered map and CT](https://github.com/nerln/rapido/blob/cb52f40cc8d666db0f8efe3a3fde43d17b756fa5/mesh/FOCUS.md#credit-and-licence). Derived measurements are [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). Changes include forming the mask, resampling, ranking and counting spatial intersections. This evaluates navigation. It does not evaluate transcription, confirm letters, establish time saved or measure prediction speed.
