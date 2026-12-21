# Rank the reader response within each estimated sheet

[Which winding scored higher? See all center, band and switch results](ink-rank-results.md) · [Per-tile measurements](ink-rank.csv)

**A common cutoff can favor one winding even if the reader responds to ink on both.** On the [first two-winding test](https://github.com/andreaenea0/scroll-layers/blob/1170241b3c4112226617999592e5c3e58a9a04fb/recto/winding/ink-pairs.md), the original field chose correctly on 95.63% of columns with ink only on w058 and 51.62% with ink only on w060. At a local change of side the score difference usually moved the right way, but only 90 of 560 pairs of choices were both right.

## Method and development results

[RankedCube](ink_rank.py) uses the same scan, inferred geometry, renders and Argus v3 responses as [Ink Cube](ink-cube.md). In each full render window, take the empirical lower percentile of the clipped log odds over supported pixels with a positive response. Map percentile 0.8 to 0.5 with a sigmoid of slope parameter 2.4 / 0.42. Reproject these values with the same interpolation as before. Unsupported pixels stay zero. All parameters are fixed across crops. There is no mesh, partner location or reference normal in the predictor.

| Development, center scores | Original | Rank | 70% rank + 30% original |
|---|---:|---:|---:|
| Balanced choice | 73.62% | 77.88% | 77.37% |
| Correct w058 when w060 blank | 95.63% | 87.58% | 90.73% |
| Correct w060 when w058 blank | 51.62% | 68.19% | 64.01% |
| Both choices right on a local change of side | 16.07% | 55.54% | 43.75% |
| Contrast order correct | 91.43% | 89.82% | 92.14% |
| Paired blank called positive at 80% recall | 53.90% | 51.46% | 51.68% |

The original run was fixed before scoring. We used its results to diagnose an imbalance, explored neighborhood statistics on these labels and compared 16 alternatives on the same 62 crops. Rank had the highest balanced center choice of these variants. Improvements in this table are **development results**. Losing absolute evidence is a risk. In particular a sheet without real ink can still have high percentiles. Use this score to compare locations and inspect the CT. A high score alone does not establish that ink is present.

## Confirmation plan fixed before scoring Rank on these locations

Use all complementary columns from the original geometry match. At least one endpoint must lie in the six [previously excluded tiles](ink-1447.md). This gives 4,422 different columns, 2,577 with discordant labels and 455 local switches. Only the original predictor has been evaluated on the earlier six-tile benchmark. We inspected counts and geometry before this comparison. These are other pairings of the same public scan, with potential overlap with earlier CT and label experiments.

- **Primary test.** On the 2,257 columns that do not use any of the 62 development crop origins, compare Rank against the original. Require a gain in balanced center choice on the 1,196 discordant columns and more pairs with both choices strictly right on the 209 switches. Rank must improve both to pass. Use the same [definitions and tie rules](ink-pairs.md#scoring).
- **Also report** all 4,422 columns, both class directions, the local contrast order, the ±28 μm band, blank errors and the 70/30 mixture. These do not replace the primary test. Rank can fail even if another variant improves.
- Twenty-five crop origins suffice for all primary queries. Adjacent 256³ crops at stride 192 overlap. Distinct origins do not guarantee distinct voxels. Requiring no shared input voxels leaves only 419 discordant columns, all positive on w058, and zero switches. These points are highly correlated and unsuitable for an independent-trials significance claim.
- For a broader related benchmark see [OneSheet Duet](https://github.com/praysimanjuntak/onesheet/tree/7a6afc3e5a8605263a2b0b37460a94c3da871a27#duet-which-surface-carries-ink). It uses separate labels at both endpoints with a different spatial match and test population. We plan to also test the fixed models there. No Duet scores or pair membership enter prediction.

## Reproduction

After [CPU setup](ink-cube.md#quick-check-on-pherc-841), run the confirmation and the original selection separately. The three fields share a single pass of the reader. Omit `--weights` for counts only.

```sh
python3 -m recto.winding.ink_rank --fetch cache --weights cache/argus-v3.pth
python3 -m recto.winding.ink_rank --fetch cache --weights cache/argus-v3.pth --development
```

For a single 256³ crop, use `RankedCube(cube, radial, read).dense()`. The result is a float32 3D score field in native z,y,x order. The default `InkCube` remains unchanged. [Sources and licenses](../../DATA_SOURCES.md#ink-from-raw-ct-crops).
