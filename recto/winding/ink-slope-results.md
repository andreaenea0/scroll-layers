# Follow the CT between marks on three scrolls

With **six simulated XYZ marks per panel**, updating the surface from CT normals increased mean coverage of labelled ink from **77.27% to 88.60%** within four voxels. The largest connected area of correctly covered reference quads grew from **7.497 to 11.002 mm²** and adjusted average precision from **0.46361 to 0.56797**. Each panel has equal weight.

The [two pre-specified comparisons](https://github.com/andreaenea0/scroll-layers/blob/3b4d5b3365e6eeba47a93a5158b07d5053e676fe/recto/winding/ink-slope.md#comparison) on area and adjusted AP passed, both overall and on **PHerc. 841**. The corrections were developed on the 9B and 500P2 panels using geometric distances. Only 841 was withheld from that development. All three panels have been used in earlier experiments.

[Run the refinement](ink-slope.md) · [Evaluation protocol](ink-tie.md#three-panel-test) · [New measurements](ink-slope-results.json) · [Control measurements](ink-tie-results.json)

## What changes for an annotator?

**Height** interpolates physical height directly. **Ink Tie** interpolates a coordinate that follows CT texture. **Ink Slope** starts from Ink Tie, samples CT normals on the moving grid, then integrates their slope while preserving the original marks. It is an option on the same command, `--slope`. The fitted grids can be exported to VC3D. Neither the reader nor labels decide where the grids run.

The [fixed test](ink-span.md#three-panel-comparison) spans 522,481 labelled locations including 135,310 positives. All methods see the same tiles and the same simulated marks selected from reference geometry. Reader V4 scores the resulting surface. Adjusted AP is average precision on reached sites multiplied by the fraction of all positive sites reached. The area metric counts side-connected complete reference quads with four passing corners. These two measures reward different properties. Additional blank coverage can lower the ranking score.

| Method | Marks | Sites reached | Ink reached | Largest mm² | AP at 2 | AP at 4 | AP at 8 | Distant ink reached |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Height | 3 | 36.69% | 32.46% | 3.535 | 0.09218 | 0.16856 | 0.25680 | 29.98% |
| Ink Tie | 3 | 47.73% | 52.71% | 5.060 | 0.23223 | 0.38392 | 0.41765 | 48.53% |
| Ink Slope | 3 | 68.41% | 83.02% | 10.162 | 0.38423 | 0.65248 | 0.63126 | 81.83% |
| Height | 6 | 34.27% | 37.74% | 2.872 | 0.13672 | 0.22230 | 0.29871 | 39.70% |
| Ink Tie | 6 | 65.11% | 77.27% | 7.497 | 0.41278 | 0.46361 | 0.50097 | 74.88% |
| Ink Slope | 6 | 78.82% | 88.60% | 11.002 | 0.47525 | 0.56797 | 0.58025 | 87.69% |
| Height | 12 | 41.84% | 40.93% | 3.779 | 0.11583 | 0.20027 | 0.32493 | 30.12% |
| Ink Tie | 12 | 83.29% | 90.21% | 11.000 | 0.46265 | 0.52484 | 0.56343 | 90.18% |
| Ink Slope | 12 | 84.37% | 89.35% | 11.570 | 0.45568 | 0.53711 | 0.58774 | 89.20% |

All AP columns are adjusted for missed positives. Numbers in column headings are native voxels. Coverage and area use four voxels. Distant locations are at least 64 voxels from every supplied mark. Each entry is an equal-panel mean.

## Where it helps and where it hurts

Entries read **Ink Tie → Ink Slope** at the four-voxel threshold.

| PHerc. | Marks | Ink reached | Largest mm² | Adjusted AP |
|---|---:|---:|---:|---:|
| 841 | 3 | 39.63% → 79.98% | 7.989 → 11.437 | 0.25609 → 0.46207 |
| 9B | 3 | 86.04% → 84.31% | 3.347 → 3.256 | 0.65005 → 0.80932 |
| 500P2 | 3 | 32.46% → 84.77% | 3.844 → 15.791 | 0.24562 → 0.68605 |
| 841 | 6 | 81.37% → 80.24% | 10.735 → 11.187 | 0.49226 → 0.51022 |
| 9B | 6 | 99.92% → 100.00% | 4.466 → 4.653 | 0.53941 → 0.51500 |
| 500P2 | 6 | 50.54% → 85.58% | 7.290 → 17.166 | 0.35916 → 0.67870 |
| 841 | 12 | 89.76% → 83.90% | 13.773 → 12.331 | 0.50772 → 0.55100 |
| 9B | 12 | 100.00% → 100.00% | 5.087 → 5.153 | 0.41582 → 0.41334 |
| 500P2 | 12 | 80.88% → 84.16% | 14.140 → 17.226 | 0.65096 → 0.64697 |

- **500P2** accounts for most of the six-mark gain. The refinement reaches 71,470 positives, up from 42,206. The largest patch more than doubles.
- **841** gains 40.35 percentage points in labelled ink coverage with three marks. At six marks area and AP rise, but the fraction of labelled ink reached falls. With twelve marks both coverage and area fall.
- **9B** loses adjusted AP at six and twelve marks. Three marks give a higher score after refinement but cover fewer sites. The proportion of blank sites reached changes substantially. A higher score does not imply a better complete sheet.

## Check the displacement before extending the surface

All nine refined grids formed a single component and reproduced their supplied marks within 0.0005 voxel. Between the marks, changes reached **34.97 voxels**. This can switch sheets. Inspect the result in native sections. The original solver remains the default.

| PHerc. | Marks | Sites reached | Ink reached | Tile boundary pairs reached | Shift p95 / max (voxels) |
|---|---:|---:|---:|---:|---:|
| 841 | 3 | 125,527 / 171,434 | 27,324 / 34,162 | 1,649 / 2,640 | 8.95 / 14.35 |
| 9B | 3 | 35,430 / 56,985 | 14,864 / 17,631 | 461 / 589 | 5.64 / 8.26 |
| 500P2 | 3 | 205,384 / 294,062 | 70,801 / 83,517 | 3,100 / 4,228 | 20.23 / 34.97 |
| 841 | 6 | 122,892 / 171,434 | 27,411 / 34,162 | 1,668 / 2,640 | 5.41 / 9.78 |
| 9B | 6 | 50,811 / 56,985 | 17,631 / 17,631 | 565 / 589 | 4.46 / 6.54 |
| 500P2 | 6 | 222,318 / 294,062 | 71,470 / 83,517 | 3,352 / 4,228 | 14.78 / 28.77 |
| 841 | 12 | 135,149 / 171,434 | 28,662 / 34,162 | 1,806 / 2,640 | 4.46 / 10.98 |
| 9B | 12 | 56,092 / 56,985 | 17,631 / 17,631 | 589 / 589 | 4.07 / 5.62 |
| 500P2 | 12 | 223,028 / 294,062 | 70,287 / 83,517 | 3,365 / 4,228 | 13.21 / 21.35 |

Pooling the six-mark counts gives **116,512** positives reached versus 87,619. Across tile boundaries, both positions were reached in **5,585 of 7,457** pairs versus 3,834. The absolute counts weight large panels more heavily.

These are ideal marks on a reference-informed footprint. The command for a new scan instead constructs a box from the supplied points. A nearby grid can still touch an adjacent sheet. There is no estimate of human marking time or transcription accuracy. Labels may include model assistance.

[CT, model and label credits](ink-tie.md#three-panel-test) · [Provenance discussion](https://github.com/ScrollPrize/villa/issues/3057) · [Data terms](../../DATA_SOURCES.md). Original code MIT. Derived data and measurements CC BY-NC 4.0.
