# One ink field, six paths through PHerc. 211

[Fixed test](https://github.com/andreaenea0/scroll-layers/blob/c531e02bffab276098a02335c7b022c6e51d65e7/recto/winding/folio-cube.md) · [Code](folio_cube.py) · [Results](folio-cube.json) · [Replay](folio-cube.md#replay)

**Both comparisons passed on the development strip.** The same CT-only ink field retains more of the published Reader v4 pattern on the known sheet than twelve voxels to either side. At locations recovered with Folio, the correlation is **0.535**, versus 0.220 using a straight loft between the same edge contours and 0.156 for cubic interpolation.

### Pearson correlation at 119,768 interior positions

Where we queried the 3D field | Reader v4 | Argus v3 | S43 20k | Secondary lattice
---|---:|---:|---:|---:
Published mesh | 0.48671 | 0.63096 | 0.34131 | 125
+12 voxels | -0.07364 | -0.08499 | -0.02294 | 1328
−12 voxels | 0.11440 | 0.14653 | 0.05974 | 279
Cubic | 0.15604 | 0.17129 | 0.20146 | 0
Edge loft | 0.22017 | 0.24316 | 0.20255 | 8
Folio | 0.53466 | 0.67692 | 0.37769 | 223

**This is weak as a pointwise test for a sheet.** Only 60,434 of 119,768 center scores (50.46%) exceed the average score at the two displaced positions. No ties. We include all interior locations, even those without ink. Do not select a depth solely by maximizing one voxel's score.

Folio's correlation exceeds that of the published mesh here. The published predictions and our estimates share inputs. Geometry errors, reader biases and the way the field is sampled can affect correlation. This comparison cannot establish that the Folio surface is more accurate than the published one. On an already fitted strip, [rendering directly along the grid](folio-211.md) gives a stronger Reader v4 correlation of 0.714. The advantage of the 3D field is that a reviewer can change the surface without evaluating the reader again.

### What the detector knew

We used 81 raw 256³ CT crops, of which 21 are on the secondary lattice. Of 718,608 total probes, 1,963 needed that fallback. Positions only determine where we evaluate the field. The reader sees the CT with its own internally estimated charts, without the supplied contours, mesh, or an axis. The mesh helped select the CT footprint and provides evaluation correspondences. Folio needs 56 simulated marks, including marks near known bends. The predictor uses frozen Argus v3 weights, so agreement with a published Argus prediction shares a model as well as a scan.

This measures signal preservation on a known strip. It does not evaluate decipherment or human recognition. [Acquisition and credit](folio-211.md#reproduce) · [Open data and terms](../../DATA_SOURCES.md)
