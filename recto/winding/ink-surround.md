# Which responses should a reader inspect first?

[Results on ten additional regions](ink-surround-results.md) · [Per-region numbers](ink-surround.json)

Use three aligned, adjacent depth-window predictions on **one surface**. The first map ranks pixels for inspection. The second keeps the uncertain pixels separate. Both use the same three network passes as the ordinary maximum.

```sh
node recto/winding/surround_map.mjs minus-reverse.tif single-reverse.tif plus-reverse.tif trial
```

Use grayscale uint8 probability TIFFs on the same raster. The command produces `trial-rank.tif` (float32, higher first) and `trial-review.tif` (uint8). The review map uses zero below the original cutoff, 128 for uncertain responses, 255 to keep. Only 255 counts as positive in the filter test. Keep the original predictions when checking a region. This map can suppress faint strokes. The rank is uncalibrated.

## Rule

Let P be the largest of the three byte scores at a pixel. Let M be the mean of the per-pixel **minimum** in a 51×51 neighborhood, clipped at the map edges. The minimum records evidence shared across depths. Nearby agreement can support a response that has shifted in the plane.

- Rank by P + floor(4M), with M rounded to float32 before multiplication. Divide by 1,275 only for display.
- Flag a response in [128,135] for review if that rank is below 520. Leave stronger responses untouched.

The [implementation](ink_surround.mjs) uses a summed area table. It needs no labels, model or GPU. Scale matters. We chose the radius on the 4× downsampled maps in [pzheng460's depth-window study](https://github.com/pzheng460/vesuvius-ink-direction/tree/e85741f732bdd88ed30e9e24badf0134b7eeb6e9/depth_windows). Large tiles need a halo of 25 pixels at each shared edge.

## Development and test plan

We know the base, support-filter and mirror results on the ten [evaluation crops](https://github.com/pzheng460/vesuvius-ink-direction/tree/e85741f732bdd88ed30e9e24badf0134b7eeb6e9/review). The following comparison is fixed before scoring the new method there. The upstream study selected the regions by ink density and supervision masks. Neither its samples nor its adjacent pixels are independent.

We used the earlier seven examples from the same three papyri to choose the score. We compared the raw peak, the second, lowest and center scores, and local averages of these or of the threshold mask. We explored square radii 2 to 96 and coefficients from −0.5 to 8. Among ranking variants we favored pooled and per-region average precision (AP) equally across the two seeds. We also examined rules with a wider radius to remove false positives. For the selected ranking, we tested protecting raw scores above different cutoffs from 132 through 256 and varying the minimum retention. The rule above keeps at least 98% of the original true positives per development specimen and seed.

| Seven development regions | Peak AP | New AP | Peak TP / FP | Retained TP / FP |
|---|---:|---:|---:|---:|
| Seed 42 | 0.83567 | 0.84592 | 130,789 / 27,471 | 129,220 / 25,359 |
| Seed 43 | 0.81946 | 0.83587 | 130,125 / 31,002 | 128,690 / 29,807 |

Seed 42 mirror AP is higher at 0.86934. The proposed filter removes fewer false positives on seed 43 here than the upstream scalar cutoff 130. The new evaluation contains sparser regions and three controls with no labelled ink, unlike the development set.

1. **Ranking.** Require pooled AP to exceed the unchanged maximum for each seed separately. Report the single-window seed 42 mirror control, which costs four evaluations. Include per-region results and omit AP where there is no positive reference.
2. **Filtering.** Apply [the original test](https://github.com/pzheng460/vesuvius-ink-direction/tree/e85741f732bdd88ed30e9e24badf0134b7eeb6e9/review/PROTOCOL.md) independently of the ranking verdict. Keep at least 98% of the peak's true positives and remove more false positives than cutoff 130 on **both** seeds. Also report errors on the three zero-ink controls. A region with no positive annotation can still contain ink.
3. No new threshold, region choice or reader after scoring. All operations use the central validation/supervision regions of the published 384² samples exactly as supplied.

Download and unpack [evidence.zip](https://github.com/pzheng460/vesuvius-ink-direction/tree/e85741f732bdd88ed30e9e24badf0134b7eeb6e9/review/downloads) into `evidence`. Run from the repository root with Node.js 20 or later. To reproduce the earlier measurements, unpack all seven [development bundles](https://github.com/pzheng460/vesuvius-ink-direction/tree/e85741f732bdd88ed30e9e24badf0134b7eeb6e9/depth_windows/samples) into a separate common root and use that root followed by `--development`.

```sh
node recto/winding/surround_check.mjs evidence > comparison.json
```

Sources are [Angelotti et al., *Vesuvius Challenge – CT Scans of Herculaneum Papyri*](https://scrollprize.org/data#how-to-cite), the annotation and Villa model contributors and [pzheng460's released crops, masks and predictions](https://github.com/pzheng460/vesuvius-ink-direction/tree/e85741f732bdd88ed30e9e24badf0134b7eeb6e9/review). Scroll Layers combines window probabilities and measures ranking and retention. Derived measurements use [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). New code is MIT.
