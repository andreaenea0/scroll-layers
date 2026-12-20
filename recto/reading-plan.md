# Does a better trace help an ink reader?

[See all 24 paired outcomes](reading.md) · [Original protocol](https://github.com/andreaenea0/scroll-layers/blob/0616b00b25856c3eab255d00ee2ef1c061f1a25e/recto/reading-plan.md)

We will take a measured left edge, grow a sheet from it with GrowPatch and render that sheet twice, before and after the [frozen persistent correction](https://github.com/andreaenea0/scroll-layers/tree/62999b65937f224ac2800589f47b1be9818d03fa/recto). On each render the same [Reader V4](https://github.com/DomRusso2/reader-v4) will score the same part of the scroll. The comparison asks whether it ranks previously annotated ink ahead of annotated background more reliably after correction.

We fixed these [24 input strips, regions and hashes](reading-plan.json) before growing the proposals. They come from five PHerc. 139 windings outside our [geometric comparisons](spatial.md). We chose areas with enough labeled ink and background. The experiment measures agreement with existing annotations on a public training corpus. **The ink model may already have seen these labels.** The annotations are imperfect and there is no infrared truth for an intact scroll. This experiment cannot demonstrate a new reading or estimate performance on unannotated areas.

## Fixed outcome

* Primary outcome is the change in mean **average precision** across the 24 regions, each weighted equally. Use scikit-learn's non-interpolated `average_precision_score` on all supervised pixels of each 320 × 320 central evaluation square. Compare GrowPatch plus `--carry` with that exact GrowPatch proposal. No fitting to ink labels or choosing the better proposal after scoring.
* Also report AUROC, region counts, per-winding means, geometric agreement within two voxels using the [same evaluator](refit.md), and results on the official surface volumes. The latter provide context and have no role in the paired change.
* Keep all regions, including losses. If a method cannot produce a readable file after checking the inputs and restoring any missing public data, give that method zero for that region. A failed GrowPatch proposal gives both methods zero. Do not silently drop difficult pixels or renormalize by coverage.

## Public inputs

[Scroll Prize's native 9.362 µm labels](https://huggingface.co/buckets/scrollprize/datasets/tree/ink_9um/labels/native9-scrollprizeorg-21slices) supply ink labels and supervision masks on plane 14. Use the same [Vesuvius Challenge bucket](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/index.html) as for the geometry benchmark. All paths are recorded relative to their respective roots. This test uses the non-t2 mesh paired with each label canvas. The scan is PHerc0139, volume 20250728140407.

| Winding | Regions | Reference checks · CT correlation | Reference checks · ink AP |
|:---|---:|---:|---:|
| [w035](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0139/segments/20260317000000-w035_2026031718/mesh/20260317000000-on-20250728140407-9.362um.tifxyz/meta.json) | 6 | 0.9929 | 0.9444 |
| [w039](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0139/segments/20260302000000-w039_2026030210/mesh/20260302000000-on-20250728140407-9.362um.tifxyz/meta.json) | 4 | 0.9905 | 0.8050 |
| [w040](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0139/segments/20250831000000-w040_2025083102/mesh/20250831000000-on-20250728140407-9.362um.tifxyz/meta.json) | 6 | 0.9950 | 0.9517 |
| [w041](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0139/segments/20260108000000-w041_2026010816/mesh/20260108000000-on-20250728140407-9.362um.tifxyz/meta.json) | 3 | 0.9915 | 0.9794 |
| [w044](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0139/segments/20260115000000-w044_2026011522/mesh/20260115000000-on-20250728140407-9.362um.tifxyz/meta.json) | 5 | 0.9943 | 0.8863 |

The two checks use only the first selected region on each existing reference. The first is the correlation between the 17 input layers rendered by VC3D and their published counterparts. The second uses Reader V4 on the published layers. We used the first winding to resolve normal direction and the half-voxel convention of the 28-layer stack. Neither check uses a newly grown surface.

## Region selection

Coordinates in the manifest use row, column order and start at zero. To reconstruct a case, use the listed origin and the 224 × 224 window in the [benchmark model grid](https://github.com/nestorvfx/RectoLocalScrollSolvers/tree/54435f432b755469c4214105037507f667dd18f9). Use `_to_model_grid` on the whole mesh at 47.46 µm per interval, keeping its returned row and column steps. The known strip occupies rows 52 through 171, columns 12 through 51. The target occupies the same rows, columns 52 through 171. The 120 × 160 active rectangles do not overlap within a winding. Unused outer margins can overlap. Each seed digest covers the complete 224 × 224 XYZ input as row-major little-endian float32 triples with −1 outside the seed. Together the cases contain 115,200 supplied and 345,600 target coordinates.

Selection used grid validity and annotation coverage. Reduce the binary supervision mask and its intersection with ink to 16 × 16 block averages with Pillow BOX on 0–255 images, trimming partial blocks. Consider 20 × 20 reduced windows with one block of margin. Let P be the sum for supervised ink and B the remaining supervised sum. Require P and B at least 6,000 each. Locate the native center in the model grid by dividing by 20 and by the corresponding model step, rounding to the nearest grid coordinate. Subtract 112 on each axis for the case origin. Require the whole case to fit the grid, with all active points and a two-cell border valid. In each winding rank candidates by P × B / (P + B), breaking ties by row then column. Take up to six, greedily excluding overlaps of active rectangles. Sampling is restricted to the annotated sites.

## Trace and render

Follow the [growth protocol](refit.md#reproduce-one-trial-or-the-full-set) with a 40-column seed, side layout and 120-column target, then run [persistent correction](carry.md#reproduction). Use the same raw CT and public M7 data as before. Tracing uses just the supplied strip and CT-derived inputs. Reader V4 receives the 17 rendered layers. The held mesh and labels are reserved for evaluation.

Render both fine grids with [VC3D](https://github.com/ScrollPrize/villa/tree/728f25be9a086c530cfaed82836b3da0036dc1db) at level zero, unit scale, bicubic interpolation, 28 slices, flipped normals. Take a centered 384 × 384 crop at (376, 376) on the 1,136 × 1,136 canvas. Feed layers 6 through 22 inclusive to [Reader V4](https://huggingface.co/domenicor046/reader-v4) in evaluation mode. Use the published robust normalization (clip to the first and 99th percentiles, subtract the median and divide by 1.4826 times the median absolute deviation), float32 CPU inference, one forward pass and sigmoid ink scores. Use the same layer convention in the public reference volume at the listed native center.

## Match pixels after inference

Growth can stretch the surface chart. For each supervised native pixel, query its XYZ in the original registered mesh at the pixel center, with bilinear interpolation at (row + 0.5, column + 0.5) divided by 20. Construct a second XYZ array on the rendered GrowPatch grid, also bilinear. For each axis its grid coordinate is 112 + (crop index − 191.5) × 9.362 / 47.46. Use the closest of the 384 × 384 GrowPatch samples in 3D Euclidean distance as the lookup index for **both** probability maps. The common lookup prevents a change in scoring alignment from favoring the correction. It may favor the original trace and can produce many-to-one matches. Retain even distant or boundary hits. Report match distances. Use the registration for scoring only.

[Mesh and CT credits](../DATA_SOURCES.md) · [Reader V4 weights](https://huggingface.co/domenicor046/reader-v4) · [Label provenance](https://huggingface.co/buckets/scrollprize/datasets/resolve/ink_9um/README.md)
