# One contour is enough on some stretches

[Fixed test](https://github.com/andreaenea0/scroll-layers/blob/258267f3c60534a1ec15d3b2e83e3cec8d3a91de/recto/winding/carry.md) · [Run on a new contour](carry.md) · [PHerc. 211 measurements](carry-211.json) · [PHerc. 1203 by direction](carry-1203.json)

**The long-distance transfer test failed.** Of 373,722 reference positions at least 280 voxels from the only guide on PHerc. 1203, Carry came within four voxels of 6.99%. Integrating the normal at each point reached 9.86%. A clean grid can follow the wrong material. For the shorter, well studied strip on PHerc. 211, one marked slice retained much of the published ink signal between turns.

## Development strip on PHerc. 211

Use 28 simulated marks **only at Z 8816**, with extra marks at known bends. We score each reference against the corresponding sub-arc of the output curve at that Z. The sparse CT footprint was selected with the known mesh. Each output preserves every mark and has 105 rows and 1,443 columns. The three moving methods produced roughly 2.16 cm² apiece on this same strip. There were no opposing local normals, opposing triangles or nonadjacent segment contacts on any of the 417 integer XY sections of any grid.

Method | Within 2 / 4 / 8 voxels, at least 40 from guide | Within 4 | Within 4, at least 160 from guide | Mean distance, at least 40 from guide
---|---:|---:|---:|---:
Copy | 15,794 / 29,934 / 52,312 | 24.38% | 14.68% | 17.763
Normal | 75,050 / 103,191 / 115,173 | 84.05% | 74.57% | 2.457
Farnebäck | 64,077 / 92,249 / 109,753 | 75.13% | 64.27% | 3.297
Carry | 76,947 / 102,296 / 114,612 | 83.32% | 71.03% | 2.607

The first group contains 122,778 points, the second 37,043. The controls and Carry receive the identical guide trace. [Source](carry_211.py).

### Does the ink pattern survive?

We used the [same Argus v3 rendering and reference correspondence](folio-211.md) on each output. Each entry is Pearson correlation with one of three published model predictions. The first number uses the same 119,768 interior locations as the two-guide trial. The second keeps the 92,959 also at least 40 voxels from the single guide.

Method | Argus v3 | Reader v4 | S43 20k
---|---:|---:|---:
Copy | 0.40045 / 0.33500 | 0.30119 / 0.24661 | 0.31650 / 0.27770
Normal | 0.86391 / 0.83938 | 0.71255 / 0.71271 | 0.47217 / 0.45940
Farnebäck | 0.81019 / 0.77475 | 0.66234 / 0.65853 | 0.46553 / 0.44896
Carry | 0.86271 / 0.83675 | 0.71095 / 0.71215 | 0.44300 / 0.42919

For comparison, **two** rows of 28 marks with Folio gave 0.90166, 0.71419 and 0.46351 on the same first set of positions. Two-guide Folio and the one-guide methods differ as algorithms as well as in guide count. These data do not establish equal performance elsewhere or a measured reduction in human time. The predictions can share errors and the Argus comparison shares a reader. No human reading is inferred.

## Transfer across 14 bands of PHerc. 1203

One contour of 25 evenly spaced marks at one edge, then the opposite edge in a separate run. All 28 directions count. Distance is to the closest supported XY segment at matching Z. Each cell below shows counts within **2 / 4 / 8 voxels**. The first column is the primary distance band. Rows 388 and later are the last eight output rows measured from the guide.

Method | At least 280 (373,722) | At least 40 (1,012,599) | At least 388 (86,210)
---|---:|---:|---:
Copy | 2,865 / 5,743 / 11,324 | 6,376 / 12,761 / 25,653 | 536 / 1,057 / 2,112
Normal | 19,211 / 36,865 / 70,594 | 79,201 / 153,507 / 287,470 | 3,688 / 7,008 / 13,530
Farnebäck | 18,220 / 35,787 / 70,880 | 94,588 / 182,237 / 333,493 | 3,896 / 7,575 / 15,109
Carry | 12,975 / 26,117 / 56,383 | 76,974 / 148,537 / 286,528 | 2,269 / 4,656 / 10,172

Carry won the primary four-voxel count in eight directions against Normal and thirteen against Farnebäck. The comparison includes every eligible reference point even if the corresponding material moved out of the scan window. Overlaps across directions count twice. The transfer data include surface fits of uncertain accuracy, and the original selection required known geometry at both ends.

### Review warnings

Method | Directions touching margin | Unsupported vertices out of 1,157,205 | XY segment contacts | Opposing triangle pairs | Opposing adjacent normals | Max edge
---|---:|---:|---:|---:|---:|---:
Copy | 0 | 0 | 0 | 0 | 0 | 4.12
Normal | 9 | 30,455 | 6,424 | 3,679 | 2,351 | 27.18
Farnebäck | 10 | 21,699 | 0 | 74 | 114 | 25.98
Carry | 20 | 37,554 | 0 | 0 | 0 | 14.78

The transfer evaluator checks the 105 output contours per example. It scores supported parts of a trace even if others leave the margin. The ordinary CLI rejects the whole result in such a case. In particular, 20 of the 28 Carry outputs need a larger XY window or a shorter span. Farnebäck and Normal have many local warnings. Stay close to a verified guide and check the CT before continuing.

[Protocol and reproduction](carry.md#fixed-pherc-1203-check) · [CT and upstream data terms](../../DATA_SOURCES.md)
