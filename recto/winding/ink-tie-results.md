# One sheet through six marks on three scrolls

**Six simulated XYZ marks per panel reached 77.27% of labelled ink within four voxels**, against 37.74% using direct height interpolation through the same points. The mean largest connected patch of correctly covered reference quads grew from **2.872 to 7.497 mm²**. Average precision adjusted for missed ink rose from **0.22230 to 0.46361**. We give each of the three panels equal weight. Both primary measures improved on **all three scrolls**, passing the [fixed comparison](https://github.com/andreaenea0/scroll-layers/blob/719db86edceb483f94ca6745a7ef8e85045be345/recto/winding/ink-tie.md#three-panel-test).

[Refine the same surfaces with CT normals](ink-slope-results.md) · [Use your own VC3D marks](ink-tie.md#local-use) · [Run the comparison](ink-tie.md#three-panel-test) · [Full measurements](ink-tie-results.json) · [Automatic and single-mark tests](ink-span-results.md)

**Layer** interpolates the CT-derived layer coordinate, then solves for the actual surface. **Height** interpolates the physical depth directly. Both use the same global frame, thin plate interpolation, mark correction, connectivity and checks, and use Reader V4 on the whole surface. All 18 fitted grids were single components with less than 0.0005 voxel error at the supplied marks. No reader or ink labels chose the marked locations or entered either fit. The tile set and simulated points come from the reference, so placement information is available to both methods.

## Equal-panel means

The experiment covers 522,481 labelled sites, including 135,310 positives. We score average precision among reached sites times the fraction of all positives reached. Areas count complete reference quads with four passing corners. The largest area counts a single side-connected group. The last three columns use the primary four-voxel threshold.

| Method · marks | Adjusted AP at 2 | At 4 | At 8 | Ink reached | Largest mm² | Total mm² |
|---|---:|---:|---:|---:|---:|---:|
| Height · 3 | 0.09218 | 0.16856 | 0.25680 | 32.46% | 3.535 | 3.895 |
| Layer · 3 | 0.23223 | 0.38392 | 0.41765 | 52.71% | 5.060 | 5.714 |
| Height · 6 | 0.13672 | 0.22230 | 0.29871 | 37.74% | 2.872 | 3.326 |
| Layer · 6 | 0.41278 | 0.46361 | 0.50097 | 77.27% | 7.497 | 8.137 |
| Height · 12 | 0.11583 | 0.20027 | 0.32493 | 40.93% | 3.779 | 4.213 |
| Layer · 12 | 0.46265 | 0.52484 | 0.56343 | 90.21% | 11.000 | 11.218 |

## Per panel at four voxels

At six marks, pooling sites gives **87,619 versus 36,874** reached positives. Across the 7,457 pairs of neighbors divided by tile boundaries, both positions were reached in 3,834 pairs versus 1,766. This measures coverage across tile boundaries. It cannot certify layer identity. See [the geometry protocol](ink-span.md#three-panel-comparison).

| PHerc. | Method · marks | Ink reached | Blank reached | Adjusted AP | Largest mm² | Crossing pairs |
|---|---|---:|---:|---:|---:|---:|
| 9B | Height · 3 | 11,316 / 17,631 | 29,110 | 0.26197 | 3.664 | 474 / 589 |
| 9B | Layer · 3 | 15,170 / 17,631 | 22,442 | 0.65005 | 3.347 | 473 / 589 |
| 9B | Height · 6 | 13,614 / 17,631 | 25,294 | 0.42551 | 3.537 | 329 / 589 |
| 9B | Layer · 6 | 17,617 / 17,631 | 31,658 | 0.53941 | 4.466 | 565 / 589 |
| 9B | Height · 12 | 14,358 / 17,631 | 32,502 | 0.33370 | 4.268 | 476 / 589 |
| 9B | Layer · 12 | 17,631 / 17,631 | 37,788 | 0.41582 | 5.087 | 589 / 589 |
| 500P2 | Height · 3 | 22,129 / 83,517 | 64,171 | 0.20873 | 6.304 | 918 / 4,228 |
| 500P2 | Layer · 3 | 27,112 / 83,517 | 42,971 | 0.24562 | 3.844 | 725 / 4,228 |
| 500P2 | Height · 6 | 18,552 / 83,517 | 36,657 | 0.16429 | 3.234 | 912 / 4,228 |
| 500P2 | Layer · 6 | 42,206 / 83,517 | 74,783 | 0.35916 | 7.290 | 1,467 / 4,228 |
| 500P2 | Height · 12 | 26,768 / 83,517 | 50,996 | 0.25572 | 5.485 | 890 / 4,228 |
| 500P2 | Layer · 12 | 67,545 / 83,517 | 123,512 | 0.65096 | 14.140 | 2,606 / 4,228 |
| 841 | Height · 3 | 2,287 / 34,162 | 14,502 | 0.03497 | 0.636 | 268 / 2,640 |
| 841 | Layer · 3 | 13,538 / 34,162 | 77,937 | 0.25609 | 7.989 | 1,378 / 2,640 |
| 841 | Height · 6 | 4,708 / 34,162 | 22,327 | 0.07711 | 1.845 | 525 / 2,640 |
| 841 | Layer · 6 | 27,796 / 34,162 | 90,643 | 0.49226 | 10.735 | 1,802 / 2,640 |
| 841 | Height · 12 | 3,182 / 34,162 | 25,693 | 0.01141 | 1.583 | 483 / 2,640 |
| 841 | Layer · 12 | 30,665 / 34,162 | 119,602 | 0.50772 | 13.773 | 2,147 / 2,640 |

## At least 64 voxels from every marked point

The distant positions differ across budgets. The count pools all panels. The three scores use equal-panel means. At six marks, **74.88%** of distant labelled positives were reached using layer coordinates, against **39.70%** with direct interpolation.

| Method · marks | Distant sites | Sites reached | Ink reached | Adjusted AP |
|---|---:|---:|---:|---:|
| Height · 3 | 467,535 | 34.68% | 29.98% | 0.14561 |
| Layer · 3 | 467,535 | 42.50% | 48.53% | 0.36056 |
| Height · 6 | 413,704 | 32.01% | 39.70% | 0.22026 |
| Layer · 6 | 413,704 | 59.25% | 74.88% | 0.46255 |
| Height · 12 | 280,578 | 31.82% | 30.12% | 0.28227 |
| Layer · 12 | 280,578 | 79.85% | 90.18% | 0.74503 |

## Limits

- At three marks the largest area is **smaller** for Layer on 9B and 500P2. Even at six marks only 42,206 of 83,517 positives on 500P2 are reached.
- Adding more marks increases geometric coverage here. It can lower the ranking score. On 9B, Layer with twelve marks reaches all 17,631 positives, but also more blank sites, and scores only 0.41582 compared with 0.65005 at three. The distant twelve-mark result for 9B has only 2,711 positions including 2,657 positives. The high positive fraction makes that ranking unusually easy.
- The controls isolate the contribution of the integrated local CT field. These are reused panels and ideal marks. We have no measured annotation-time saving, no guaranteed path through a fold and no independent transcription. Labels can include model assistance. See the [provenance question](https://github.com/ScrollPrize/villa/issues/3057).

[CT, model and label credits](ink-tie.md#three-panel-test) · [Data terms](../../DATA_SOURCES.md). Public scans and derivatives are CC BY-NC 4.0.
