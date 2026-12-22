# Ten marks per strip on PHerc. 1203

[Fixed test and method](https://github.com/andreaenea0/scroll-layers/blob/2b90e2de14b375b9eedab75782b7a3c4865e6103/recto/winding/folio.md#fixed-transfer-test) · [Per-band measurements](folio-1203.json) · [Source](folio_transfer.py)

With five marks on each of two slices spaced 416 voxels apart, Folio reduced mean interior distance from **57.42 to 11.67 voxels** relative to the CT edge loft. It won the four-voxel comparison in **14 of 14** eligible bands against both controls. **Most positions still miss at four voxels.** Nine grids also have local orientation warnings. Ten guide clicks on these strongly deformed bands are insufficient for unattended use.

[Follow-up using two integration orders](crossflow.md) reached 37.66% on these same bands with ten marks. It lost on shorter patches of other meshes.

[Follow-up with a shared depth field](strata-1203.md). The ten-mark method struggled to transfer. With 45 marks per transfer band, the common-coordinate fit reached 69.91% within four voxels.

## At least 40 voxels from both ends

All 452,429 valid reference samples, including the outputs with orientation warnings. The common distance is to the corresponding interval of the surface at the same Z. Each count includes smaller distances.

| Method | Within 2 | Within 4 | Within 8 | Mean distance |
|---|---:|---:|---:|---:|
| Cubic | 13,657 (3.02%) | 27,477 (6.07%) | 55,037 (12.16%) | 57.83 |
| CT edges and linear loft | 13,098 (2.90%) | 25,689 (5.68%) | 51,635 (11.41%) | 57.42 |
| Folio | 68,128 (15.06%) | 128,481 (28.40%) | 228,070 (50.41%) | 11.67 |

## Including the ends

All 560,170 eligible reference positions. Each reference was grown by software. Reference errors and overlaps are possible, especially across severe bends.

| Method | Within 2 | Within 4 | Within 8 | Mean distance |
|---|---:|---:|---:|---:|
| Cubic | 25,940 (4.63%) | 51,027 (9.11%) | 96,553 (17.24%) | 49.82 |
| CT edges and linear loft | 28,040 (5.01%) | 54,130 (9.66%) | 100,746 (17.98%) | 48.99 |
| Folio | 92,657 (16.54%) | 171,565 (30.63%) | 294,379 (52.55%) | 10.93 |

## All bands

The three method columns count interior hits within four voxels. The final two columns give the number of cells whose two triangle normals oppose each other and the number of adjacent column pairs whose first triangle normals oppose each other, respectively. Both tests include zero dot products. The control grids have zero warnings on both checks. A smooth interpolant can still run through the wrong material.

| Segment suffix after auto_grown_ | Start Z | Interior | Cubic | Loft | Folio | Opposing triangles | Opposing neighbors |
|---|---:|---:|---:|---:|---:|---:|---:|
| 20250923163217042 | 6400 | 32725 | 3932 | 2724 | 10968 | 13 | 125 |
| 20250923163219195 | 6400 | 32725 | 2694 | 2784 | 15314 | 0 | 0 |
| 20250923163223390 | 6400 | 32725 | 5225 | 5258 | 10065 | 0 | 0 |
| 20250923163227956 | 6400 | 32725 | 6493 | 4747 | 13149 | 0 | 0 |
| 20250923163230146 | 6400 | 32725 | 5398 | 6706 | 18203 | 0 | 0 |
| 20250923163217042 | 6848 | 28369 | 455 | 366 | 8836 | 3 | 175 |
| 20250923163219195 | 6848 | 31361 | 336 | 312 | 5137 | 25 | 340 |
| 20250923163223390 | 6848 | 32725 | 182 | 314 | 7733 | 8 | 194 |
| 20250923163227956 | 6848 | 32725 | 390 | 400 | 5978 | 3 | 190 |
| 20250923163230146 | 6848 | 32725 | 443 | 472 | 6148 | 8 | 239 |
| 20250923163231537 | 6848 | 32725 | 795 | 646 | 8048 | 0 | 0 |
| 20250923163217042 | 7296 | 32724 | 437 | 426 | 4086 | 1 | 5 |
| 20250923163219195 | 7296 | 32725 | 554 | 491 | 4245 | 16 | 405 |
| 20250923163230146 | 7296 | 32725 | 143 | 43 | 10571 | 7 | 202 |

At 9.362 µm, summing the grid triangle areas gives 8.462, 8.570 and 9.760 cm² for Cubic, Loft and Folio. These totals count overlap and grid distortion. They give no estimate of unique newly recovered area. Two adjacent triangles can also agree while the grid self-intersects elsewhere. Inspect each proposal in XY.

[How to run Folio](folio.md) · [Open data and credits](../../DATA_SOURCES.md)
