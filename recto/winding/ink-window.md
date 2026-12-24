# Which written layer passes through these rough boxes?

**A scoring model for ink can help choose the geometry.** On each of three previously studied pieces of papyrus, the top proposal out of 21 reached the most annotated ink within four voxels. Selecting the best fitting boxes alone reached **38.56%** of the ink on average. Adding ink contrast raised that to **91.76%**. The scorer sees the fitted CT stacks. The only hint about the target is which overlapping CT boxes to use.

[Try it locally](#try-a-local-volume) · [Test one regular box](ink-box.md) · [Download all 63 results](ink-window-results.json) · [Original protocol](https://github.com/andreaenea0/scroll-layers/blob/5ca1c485731f4007345adc9c66ba7235e98d4f5b/recto/winding/ink-window.md)

## What it looks like on PHerc. 9B

![A section of the scan with 21 candidate surfaces, the public ink annotation, and the reader's map on three of the surfaces](ink-window-9b.png)

The white lines are the 21 candidate surfaces, 6 voxels apart, through five CT boxes. The boxes were laid along the annotated piece. Ink label values were reserved for scoring; the geometry of the annotated piece defines the corridor. The surface in the middle of the corridor reaches none of the annotated ink. The surface with the strongest ink contrast, at offset 12, reaches 96%.

The reader marks a second spot on the chosen surface. The annotation has no marked ink in this region. Eligible reached sites without ink count against the adjusted AP. We do not claim a reading.

Adapted from *Vesuvius Challenge - CT Scans of Herculaneum Papyri* (Angelotti, Parsons, Johnson, Dal Prà, Rudolph, Tafforeau, Mirone, Henderson, Schilling, McDonald, Josey, Nader, Parker, Seales), volume 20250521125136 of PHerc. 9B at 8.640 µm, and from the ink panel that [HTC682](https://github.com/HTC682/ink-in-3d/blob/e6c80d47f83d19d056ad8aad7da31a146c3afa03/SOURCES.md) extracted, registered and resampled (`PHerc0009B.npz`, SHA-256 `b626087d659de8f162cf47c809442368a4dc1c87e389426027a14b334a84faf0`). Changes: we cut a section, drew our surfaces on it and show what Reader V3 gives on three of them. The picture is under [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). Its sources do not endorse it.

## Result on three corridors

The boxes follow the annotated piece. Their arrangement carries information about where the page goes. **This is a guided search.** The individual sites, marks, reference normals, and ink labels were withheld from the search. We used the same 5, 19 and 12 overlapping 256³ CT tiles as before. PHerc. 9B used CT alone, and 500P2 and 841 also used the registered M7 predictions. We fitted one connected grid at each of 21 starting levels, read it with Reader V3, and ranked the grids. The chosen **single surface** was then compared with all eligible reference sites.

| PHerc. | Offset | Rank of best ink coverage | Positive sites reached | Coverage | Adjusted AP | [One mark](read-one.md) AP |
|---|---:|---:|---:|---:|---:|---:|
| 9B | 12 | 1 | 16,991 / 17,631 | 96.37% | 0.85920 | 0.83225 |
| 500P2 | -6 | 1 | 72,409 / 83,517 | 86.70% | 0.65464 | 0.62017 |
| 841 | -12 | 1 | 31,501 / 34,162 | 92.21% | 0.67578 | 0.68575 |

| PHerc. | All sites reached | Missing or >8 | Largest region (mm²) | Three offsets | Positives in union | Time (s) |
|---|---:|---:|---:|---|---:|---:|
| 9B | 45,044 / 56,985 | 77 | 3.796 | 12, 24, 6 | 17,631 | 456.3 |
| 500P2 | 234,033 / 294,062 | 6,181 | 18.303 | -6, -12, -30 | 76,884 | 1221.7 |
| 841 | 157,009 / 171,434 | 495 | 14.421 | -12, 6, 0 | 31,502 | 1113.2 |

Time sums the 21 individual CPU trials, including surface fitting and ink inference. Input preparation, model loading, export and evaluation are excluded. We reread all nine shortlisted TIFXYZ grids, validity masks and ink maps and checked the supported values against the stored proposals. The three-proposal union reaches 94.76% of positives on average. This upper bound allows a different choice at each site and is **not** a single sheet.

### Does the ink ranking help?

| Selection | AP 9B | AP 500P2 | AP 841 | Mean AP | Mean ink reached | Mean largest (mm²) |
|---|---:|---:|---:|---:|---:|---:|
| Ink × box coverage⁴ | 0.85920 | 0.65464 | 0.67578 | 0.72987 | 91.76% | 12.174 |
| Closest level | 0.00000 | 0.69064 | 0.21565 | 0.30210 | 38.56% | 6.821 |
| Box coverage | 0.00000 | 0.69064 | 0.21565 | 0.30210 | 38.56% | 6.821 |
| Ink contrast | 0.85920 | 0.65464 | 0.67578 | 0.72987 | 91.76% | 12.174 |
| One precise mark, V3 face | 0.83225 | 0.62017 | 0.68575 | 0.71272 | 91.83% | 12.625 |

The first four lines change only the selection rule. Box coverage alone and proximity to the starting level both chose offset zero on every panel. Contrast by itself chose the same sheets as the primary rule, so this test finds no additional benefit from the coverage factor. On 500P2 the central grid had **higher AP** and reached 3,364 more sites in total, despite reaching 487 fewer positives. On 841 an accurate mark still helped.

Across all three panels the selected grids reached **120,901 of 135,310 positives** and **436,086 of 522,481 sites**. The one-mark method reached 120,010 positives and 448,034 sites. When the three panels count equally, all-site coverage falls from 87.53% with the mark to 83.41%. The mean ink coverage is almost unchanged. A precise click is also much cheaper to process.

The AP columns use [the original panel measure](ink_first.py). Interpolate the grid at the reference tangent coordinates. A hit needs supported ink sampling and Euclidean error at most four native voxels. Multiply average precision over hits by the fraction of all positives hit. Uncovered positives reduce the score, while excluding hard negatives can improve it. This is different from [normal-ray scoring](focus-rays.md). AP measures ranking against published ink annotations, not reading accuracy.

Both [older automatic methods](ink-span-results.md) scored lower on mean adjusted AP, at 0.05441 and 0.07505. The new method passed the fixed criteria below, including improvement over Ink Span on every panel. Those comparisons change several parts of the pipeline. Evidence for the value of ink contrast comes from reranking the **same 21 candidates**.

A nearby written winding could win. See [the stress test of approximate clicks](ink-choose.md) and [the separate test with only a regular cube](ink-box.md). No unseen writing is claimed.

## Original study design

Our [automatic sheet selection](ink-span-results.md) missed the designated surface completely on two of three panels. A [precise mark](ink-phase-results.md) helped considerably. Can a tracer give just **a group of CT boxes through which the sheet passes**, without picking a point on the correct layer?

The boxes are a strong spatial hint. This is like brushing a wide corridor where one wants to trace. We will reuse the exact 5, 19 and 12 tile positions derived from coverage for the earlier HTC682 comparison. We know those results, the clicked positions from previous work and the rough ranges of an integrated CT coordinate in the selected boxes. This plan precedes the new reconstructions and scores. The procedure never receives the locations **within** the boxes, the reference normals, click, labels, or previous trials. The boxes alone give away much more information than the bounding volume. Results cannot establish a search from an arbitrary location in a scroll.

## Fixed procedure

1. Estimate the layer normal in each CT cube and integrate a shared depth coordinate using Ink Span. For each cube, sample the coordinate on an 11³ lattice spanning ±94 native voxels about its center. Take the interval from minimum to maximum. Let the starting level be the midpoint between the **largest minimum** and the **smallest maximum**, even if they cross. This balances how far the estimated page must reach to meet every requested box.
2. Enumerate levels centered there, in steps of six through ±60 integrated voxel units. At each level construct an internal starting location near the mean tile center in the two tangent coordinates. Use only locations with CT support. Use the existing Ink Slope and phase correction at each location, with M7 for 841 and 500P2, CT tilt for 9B. No stability guard. Remove the local pull to the internal point in the final correction. No human mark needs to be interpolated. Keep a single connected grid with support in the input tiles. Keep failures in the record.
3. Read each resulting sheet with the direction-aware Reader V3 of [the one-mark experiment](read-one.md). Compare how consistently ink-like contrast is visible across a page. At each pixel at least 12 pixels inside the valid mask, measure the squared difference of the score smoothed at standard deviations 3 and 24 pixels. Ignore invalid samples in the convolution by dividing by the smoothed mask. Cap each contribution at 0.25. For the box coverage factor, count valid surface pixels in each 192³ interior, saturating at 1,024 per box. Average these fractions over all boxes.
4. **Primary choice.** Maximize the sum of those contrast contributions times the fourth power of the box coverage factor. Use the closer level to the starting level to break ties, then negative before positive. Two controls are the closest successful level, and the level with highest box coverage alone with the same tie rules. Also report contrast alone. This is an attempt to find writing across adjacent boxes. A different sheet can contain writing too.
5. For a secondary list of three choices, follow the primary ordering. Skip a sheet that agrees within four native voxels with an earlier one on over half the smaller support, measured at corresponding lattice sites. Report the ink coverage of their union. No combining scores by proximity to the reference.

## Decision

Use the original [panel correspondence](ink-phase.md#locked-transfer-and-comparison), the same 522,481 eligible vertices and 135,310 positives, radius four, equal panel weights. The primary output is **one grid**. A missing output earns zero. Require mean adjusted AP above both previous automatic baselines, Ink Span (0.05441) and independent Reader Support (0.07505), and higher adjusted AP than Ink Span on two or more scrolls. Also require at least 25% mean positive coverage. Report continuous area, distance beyond eight, the per-scroll results, losses and the rank of the highest-coverage proposal. Keep all methods and thresholds fixed after seeing results. To claim value from the new ink ranking, require its mean adjusted AP to exceed both layout-only controls. The older automatic controls used Reader V4 and no M7. Their comparison to this pipeline combines multiple changes.

[Data and licenses](../../DATA_SOURCES.md) · [HTC682 contributor credits](https://github.com/HTC682/ink-in-3d/blob/e6c80d47f83d19d056ad8aad7da31a146c3afa03/SOURCES.md). Public data and reported measurements under CC BY-NC 4.0. Only the credited CC BY-NC derivative picture is distributed; no raw CT, private labels or new readings are distributed.

## Try a local volume

Use the [CPU installation](hunt-demo.md#install) with a native uint8 Zarr array and a JSON list of integer origins in **Z, Y, X** order. Each origin specifies the low corner of a 256³ CT box. For example, `[[1024,2048,2048],[1024,2048,2240]]` requests two overlapping boxes. Choose boxes on the same piece of papyrus and include overlap. Keep the requested volume small. Each additional box can increase the bounding volume and the reader's memory use.

```sh
python3 -m recto.winding.ink_window scan.zarr/0 boxes.json review \
    --cache cache --fetch-weights --volume-id 20250821151531
```

Replace the example volume ID with your acquisition ID. Omit `--fetch-weights` after the initial setup. For an optional locally registered field, supply `--m7 m7.zarr/0` only if acquisition, origin, axes, pitch and dimensions match the CT. A matching shape alone cannot ensure registration.

Open `review/choices/choice-1.tifxyz` in VC3D. Check the CT on both sides of the grid, particularly where sheets touch. `ink-1.tif` and `valid-1.tif` give the corresponding score map and its support at twice the grid sampling density. Zeros outside support are placeholders. `selection.json` includes the ranking and any geometric failures. Up to two further grids appear alongside the first one. These are suggestions. Several can represent the same layer, and a crisp pattern in the wrong layer can win.

## Reproduce the fixed comparison

```sh
python3 -m recto.winding.ink_setup cache/villa-reader
export PYTHONPATH="$PWD/cache/villa-reader:$PWD"
python3 -m unittest recto.winding.test_window
for name in PHerc0009B PHerc0841 PHerc0500P2
do
    python3 -m recto.winding.ink_window_testbed "$name" "$name-window" --cache cache --fetch
done
```

The [testbed](ink_window_testbed.py) sets aside the annotations during fitting and records the boxes, all proposals and the score of each in `results.json` and its sibling files. The [search](ink_window.py) can also be run on the saved `boxes.json` with the local volume alone, using the matching M7 input for 841 and 500P2. Scores use [adjusted AP](ink-phase.md), with every missed positive lowering maximum recall. The primary proposal is the first entry in `decision.order`. Files for all 21 levels are retained locally and may require several hundred megabytes per experiment.
