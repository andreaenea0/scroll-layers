# A full line on PHerc. 172 from axis-free CT crops

Can the same predictor that separates ink from blank on [PHerc. 841](ink-depth-v3-results.md) preserve fine structure across 4,800 pixels of a real flattened scroll? This is a fixed test on the strip studied by [ViewsEngineer in ink3d](https://github.com/yuichi916/vesuvius-ink3d/blob/770107e72c785aa202f92a31e0ed4d9a7c7f85fc/RESULTS.md#pherc0172--a-line-of-text-from-ct-crops-alone). We set the comparison after checking **CT registration, file sizes, map support and value ranges**, before collecting ink predictions here.

[Full results, both modes and neighboring traces](ink-line172-results.md)

## Test

Use rows [10000, 10800) and columns [1600, 6400) of [PHerc. 172](https://scrollprize.org/data_browser/PHerc0172), segment 20250926153406 (w088). Include the entire first 480 columns and the entire right third. Use both published 7.91 µm, 53 keV reconstructions in the open bucket and both published TimeSformer maps per reconstruction. See the [complete file list and hashes](ink_line172.py). No model fitting.

- **Primary comparison** on 20241024131838. On **each** TimeSformer reference (July retreat and November 19 models), ask whether Pearson correlation after Gaussian smoothing at σ 4 px exceeds **0.783 with the mean over ±3 voxels** and **0.772 with the maximum over ±2**. Both predictions include depth zero. Require all four thresholds on the full geometric support. These are ink3d's two published numbers. This is a comparison across reports. We cannot identify the exact mask, reference version or reconstruction from those numbers. Do not select the better reference.
- **Replication** on 20261206143101 (vctomo-pag80). Apply the same four thresholds separately. This is another reconstruction of the same scroll. It does not provide an independent test of generalization to another scroll.
- **Diagnostics** for both. Also show the central sample alone, unsmoothed correlation, agreement between the two TimeSformer references, correlation after removing a broad σ 40 px background from the σ 4 px images, and the same two filtered measures within each third. Smooth first over the full field, then split. Repeat with the intersection of valid geometry and positive values on both reference maps. These checks do not replace the primary comparison.

## Which data enter the predictor?

Use [Ink Cube](ink_cube.py) exactly as in the [Reader V3 depth test](ink-depth-v3.md) with the same frozen checkpoint as ink3d. Native 256³ uint8 CT, no mesh, mark, axis, segment, label or global position as model input. Both normal directions, CPU bfloat16 reader, float32 output, no zero filtering. Tiling, geometry, inference precision and normalization may differ between projects. Reader V3 has seen other segments of PHerc. 172 according to the ink3d report.

The **evaluator** uses the mesh to select which cubes to run and where to sample the field. Bilinearly interpolate positive TIFXYZ corners at the native pixel centers, divide the row and column coordinates by 20 to get mesh indices, and use the local unit normal for the seven probes. Each of the 3,768,000 positions has a prediction at all seven depths. The external report uses 3,767,842 pixels. Background zeros in the reference count on the primary mask. Smooth predictions and references separately using normalized convolution with reflected outer boundaries. Ink agreement can reflect shared reader biases and broad shadows. It cannot establish transcription accuracy or recovery of an unknown text.

Our global grid with a stride of 192 requires **282 crops** per scan, compared with 910 in the external report. Keep only the trilinear samples that will be read out of each cube. Apply the usual [tent weights](ink_tiles.py) to the overlapping predictions before depth aggregation. The mesh never adjusts scores. Crop counts alone do not measure speed.

### Registration before inference

In two 96 × 96 windows starting at row 10,256 we tested the center plane of the released 33-layer surface volume against trilinear sampling of the native CT. The columns in the table are left edges of the windows. Pearson correlation after subtracting a σ 3 px blur supports pixel-center sampling.

| CT | Column | Integer | +0.5 row and column |
|---|---:|---:|---:|
| 2024 | 2576 | 0.8700 | 0.9997 |
| 2024 | 5392 | 0.8393 | 0.9995 |
| 2026 | 2576 | 0.8385 | 0.9999 |
| 2026 | 5392 | 0.7647 | 0.9998 |

[Additional diagnostic by distance to adjacent windings](ink-line-contact.md)

## Reproduce

Follow the [CPU setup](ink-cube.md#quick-check-on-pherc-841) through the environment exports and install `numcodecs` and `opencv-python-headless`. A CPU with fast bfloat16 is recommended. Run from this repository's root.

```sh
for i in 0 1
do
    python3 -m recto.winding.ink_line172 line --scan "$i" --fetch --align
    python3 -m recto.winding.ink_line172 line --scan "$i" --fetch --plan
    python3 -m recto.winding.ink_line172 line --scan "$i" --fetch --weights cache/reader-v3.pth
    python3 -m recto.winding.ink_line172 line --scan "$i" --fetch --score > "line/metrics-$i.json"
done
```

The third command accepts `--limit 8` to process at most eight new cubes per run. Resume in the same folder. It streams Blosc chunks from public S3. Use `--volume` pointing to an unpacked level 0 with all required chunks to read native CT locally. Use a fresh folder if changing code, input or settings. The last command requires complete coverage. It saves the three projected maps and a validity mask locally in `line/w088-v3-{0,1}.npz`.

[Angelotti et al., *Vesuvius Challenge – CT Scans of Herculaneum Papyri*](https://scrollprize.org/data#how-to-cite), the PHerc. 172 scanning, reconstruction, tracing and TimeSformer contributors, Domenico Russo for [Reader V3](https://github.com/DomRusso2/reader-v3) and ViewsEngineer for the strip and [comparison](https://github.com/yuichi916/vesuvius-ink3d). [Data terms](../../DATA_SOURCES.md) · [Open data license](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/LICENSE.txt). Derived measurements CC BY-NC 4.0, original code MIT.
