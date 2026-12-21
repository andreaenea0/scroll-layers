# Reconstructing a published strip on PHerc. 211

**Can marks on two slices recover the ink signal between them?** We simulated 28 corresponding pairs of marks at Z 8608 and 9024 in the published [PHerc. 211 segment](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/index.html#PHerc0211/segments/20261028201525-crop1711-lines123-v9/). [Folio](folio.md) reconstructed a continuous **2.17 cm²** surface across two tight bends. On the interior, correlation with the published Argus image rose from **0.476 to 0.902** over a linear loft of the same two CT traces. We also evaluated two other published images.

This is a **development example** with simulated guidance. The full reference was known when choosing the region, marks and settings. This test measures recovery of a previously imaged signal. It establishes neither new text nor human reading accuracy. [PHerc. 1203 shows the limits](folio-1203.md) when there are fewer marks on a strongly deformed sheet.

[Reproduce](#reproduce) · [Measurements](folio-211.json) · [Surface fit](folio.py) · [Rendering](folio_read.py) · [Evaluation](folio_211.py)

## Geometric recovery

First we chose 16 approximately equally spaced marks per plane from public mesh columns 6 through 292. In four difficult intervals, opposite CT traces missed the other mark by over 26 voxels on at least one plane. We added three pairs per interval. They straddle a high-curvature point selected from the **reference** using the sum of distances from the two chords. This models an informed annotator. The [28 column numbers](folio_211.py) reproduce the choices. Each final fit gets only the 56 XYZ marks and CT window.

- **Cubic** uses a cubic spline through the marks on each plane and linear interpolation between planes. It gets the same column allocation as Folio.
- **CT edge loft** uses Folio's two CT traces and the same linear interpolation.
- **Folio** also fits the interior to 3D CT orientations and uses the contrast transition found around the marks. All three get the same endpoints.

The fitted grid has **105 × 1,445** vertices with no holes. Neither triangle pair test in [the transfer comparison](folio-1203.md) detected an orientation reversal. The longest grid edge was 9.89 voxels at nominal pitch four. These local checks cannot exclude a sheet switch.

At each Z step of four we intersect the public mesh columns with the XY plane. We interpolate only between supported neighbors at one fifth of a column. For each of 149,967 defined positions we compute distance in XY to the nearest point of the output polyline **within the corresponding guide interval**. The table excludes the immediate neighborhood of each supplied mark, using a radius of 24 in Z and nominal arc coordinates (20 voxels per reference column). This leaves 146,727 positions.

| Method | Within 2 voxels | Within 4 | Within 8 | Mean distance |
|---|---:|---:|---:|---:|
| Cubic | 20,374 (13.89%) | 40,677 (27.72%) | 77,171 (52.59%) | 9.67 |
| CT edge loft | 28,895 (19.69%) | 55,131 (37.57%) | 94,523 (64.42%) | 7.59 |
| Folio | 102,823 (70.08%) | 133,405 (90.92%) | 144,655 (98.59%) | 1.75 |

## Ink after fitting

For each surface separately, sample 17 planes of raw CT along its own estimated normals. Use four sample intervals per grid edge. Run [Argus v3 by Rui Conte](https://huggingface.co/ruiconte/argus-v3/tree/dc8eaad65adda3722a8c57d93fb5cb98811e845b) on the resulting 417 × 5,777 raster, with 256² tiles, stride 160 and tapered overlap. The original paper geometry and published score images are absent from this rendering and prediction step.

The evaluator then matches each reference position to its nearest point on that method's arc as above. This uses known geometry for correspondence, so it avoids independently solving the problem of registering flattened images. We leave a margin of 40 voxels in Z and 40 nominal voxels along the strip. Each entry is Pearson correlation over the **same 119,768 positions**. Neighboring positions are dependent.

| Output of Argus on each fit | Published Argus v3 | Published Reader v4 | Published S43 20k |
|---|---:|---:|---:|
| Cubic | 0.4498 | 0.4385 | 0.4085 |
| CT edge loft | 0.4759 | 0.5455 | 0.3798 |
| Folio | 0.9017 | 0.7142 | 0.4635 |

The first column shares an ink model with our output. The other two compare different models on the same scan. All three are model predictions. Source images use different inference settings. There are no independent ink labels in this comparison.

[Query one 3D ink field on six surfaces](folio-cube-results.md) · [Work from only one marked contour](carry.md)

## Reproduce

Use the [Ink Cube environment](ink-cube.md#quick-check-on-pherc-841) including the pinned Villa reader sources and set `PYTHONPATH` as shown there. Also install `opencv-python-headless`. Start in the repository root with dedicated output directories. Download only after reviewing the data terms.

```sh
export OPENBLAS_NUM_THREADS=1
python3 -m recto.winding.folio_inputs cache/211 --fetch
python3 -m recto.winding.folio_211 cache/211/local.zarr cache/211/segment trial211 \
    --weights cache/argus-v3.pth --fetch-weights
```

[Input preparation](folio_inputs.py) checks 468 public raw blocks (936 MiB), three mesh TIFFs and three published prediction images. It builds a **sparse local scan** with the original coordinate frame. Other blocks read as zero. The earlier acquisition used the public mesh to choose a corridor. The scan is for this example only. The block footprint is listed in the code and held fixed across the four Z blocks. The actual tests used locally cached copies, verified against the same digests. Omit the weight arguments for geometry alone.

The run writes `marks.csv` and `strip.tifxyz` in the output directory. You can now repeat **just the fit and the reader** without giving them any dense reference data:

```sh
python3 -m recto.winding.folio cache/211/local.zarr trial211/marks.csv repeat.tifxyz \
    --xy-box 2176 2816 4480 4352 --volume-id 20250821151803
python3 -m recto.winding.folio_read cache/211/local.zarr repeat.tifxyz local-score.tif \
    --weights cache/argus-v3.pth
```

Keep these outputs local. The score TIFF is float32 in the reconstructed grid's own frame. For other guides the sample orientation matters. `--reverse` inverts the normal sign. We did not search orientations for this comparison.

Credit to Priyank Aranke for the [public PHerc. 211 work](https://github.com/priyankaranke/vesuvius-studio-multiscroll-cpt), the Vesuvius Challenge for the scan, segment and published images, and the original ink model authors. [Open data terms, CC BY-NC 4.0](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/LICENSE.txt) · [Data and software credits](../../DATA_SOURCES.md).
