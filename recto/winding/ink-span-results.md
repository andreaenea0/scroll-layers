# One mark across multiple CT crops

**With one simulated mark per panel**, Ink Span reached 47.69% of labelled ink within four voxels, against 9.11% for a plane through the same mark. The largest connected area of correctly covered reference quads averaged **5.846 mm² versus 1.314 mm²**. These means weight the three panels equally. The improvement on PHerc. 9B was small. **Without a mark**, the common surface missed the designated sheet entirely on two panels.

[Protocol fixed before scoring](https://github.com/andreaenea0/scroll-layers/blob/14a1aa5565796bd23e51b9e8d007ec1696650fd9/recto/winding/ink-span.md#three-panel-comparison) · [Run locally](ink-span.md#local-use) · [Full results](ink-span-results.json) · [All independent choices](ink-first-results.md) · [Several marks](ink-tie.md)

### Same inputs within each comparison

The test covers 522,481 labelled reference positions, including 135,310 positives, across 36 public 256³ CT crops. Each of the three Span workflows returned one editable, connected mesh per panel. The previous baselines open one mesh per crop. All read the resulting geometry with the same Reader V4. The comparison uses the [same score](ink-first.md#three-scroll-test-fixed-before-first-surface-scoring) with missed positives counted. Positioning relative to the reference surface is checked along each method’s own chart projection axis.

- **One mark passed both criteria.** Select the eligible XYZ nearest the spatial centroid, without consulting ink labels. Supply that point to both the CT fit and its plane control. The CT fit beats the plane in ink recall and largest connected reference area on all three panels. On 9B it gains only 0.011 mm² of connected area, loses total area and joins two fewer crossing pairs.
- **Automatic selection failed.** The ink-voted level across all 19 crops on 500P2 more than quintupled the labelled positives reached by independent Vote, from 3,201 to 16,195. The equal-panel score of 0.05441 beats Vote but loses to Agreement at 0.07503. Span beat Vote on one panel instead of the required two. An unlabelled face may carry ink. This test cannot determine that.

### Primary results at four voxels

The table gives ink and blank positions reached, AP adjusted for missed positives, total area and largest connected area of covered reference quads, and covered pairs across crop boundaries. A crossing pair counts if both neighboring reference locations from different tile interiors were reached. Area is measured on the public reference in mm². The same mark is used once across 5, 19 or 12 crops respectively.

| PHerc. | Method | Ink reached | Blank reached | Adjusted AP | Total mm² | Largest mm² | Crossing pairs |
|---|---|---:|---:|---:|---:|---:|---:|
| 9B | Auto | 0 / 17,631 | 0 | 0.00000 | 0.000 | 0.000 | 0 / 589 |
| 9B | Mark | 4,706 / 17,631 | 10,040 | 0.25451 | 1.332 | 1.332 | 197 / 589 |
| 9B | Plane | 3,882 / 17,631 | 13,104 | 0.14752 | 1.521 | 1.321 | 199 / 589 |
| 500P2 | Auto | 16,195 / 83,517 | 28,164 | 0.16324 | 3.335 | 1.661 | 587 / 4,228 |
| 500P2 | Mark | 31,702 / 83,517 | 55,915 | 0.29973 | 6.647 | 6.580 | 1,148 / 4,228 |
| 500P2 | Plane | 3,002 / 83,517 | 21,095 | 0.01312 | 1.820 | 1.772 | 211 / 4,228 |
| 841 | Auto | 0 / 34,162 | 0 | 0.00000 | 0.000 | 0.000 | 0 / 2,640 |
| 841 | Mark | 26,786 / 34,162 | 78,648 | 0.47572 | 9.627 | 9.627 | 1,498 / 2,640 |
| 841 | Plane | 587 / 34,162 | 10,001 | 0.00050 | 0.894 | 0.850 | 112 / 2,640 |

### Equal-panel means

| Method | Adjusted AP at 2 | At 4 | At 8 | Ink reached at 4 | Largest mm² at 4 |
|---|---:|---:|---:|---:|---:|
| Center | 0.01140 | 0.01884 | 0.01947 | 1.89% | 0.109 |
| Peak | 0.00550 | 0.00865 | 0.01436 | 3.08% | 0.964 |
| Weighted | 0.00861 | 0.00963 | 0.00923 | 1.23% | 0.534 |
| Vote | 0.01052 | 0.01255 | 0.01426 | 1.28% | 0.097 |
| Reader support | 0.04250 | 0.07505 | 0.11567 | 7.54% | 0.199 |
| Agreement | 0.04250 | 0.07503 | 0.11477 | 7.54% | 0.199 |
| Ridges | 0.00602 | 0.01347 | 0.02760 | 1.50% | 0.614 |
| Span automatic | 0.03640 | 0.05441 | 0.09420 | 6.46% | 0.554 |
| Span with one mark | 0.20968 | 0.34332 | 0.46542 | 47.69% | 5.846 |
| Plane with one mark | 0.02735 | 0.05371 | 0.12454 | 9.11% | 1.314 |

These are rescored public panels. The tile footprints and simulated clicks are reference-informed. A connected reference patch requires all four corners of each quad within tolerance and side adjacency of the passing quads. It can contain orientation or correspondence errors. A connected output mesh can still switch sheets. These results establish neither labor savings nor a transcription. The [complete measurements](ink-span-results.json) include output mesh sizes, per-method coverage and all thresholds.

[Reproduce](ink-span.md#reproduce-the-comparison) · [Data and attribution](../../DATA_SOURCES.md). Public scans and derivatives are CC BY-NC 4.0.
