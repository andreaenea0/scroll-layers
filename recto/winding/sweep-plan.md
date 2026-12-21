# Many surfaces from one PHerc. 139 prediction box

[Extractor](sweep.py) · [Graph output](rings.cpp) · [Matched test](sweep_test.py) · [Analytic checks](test_sweep.py) · [Inputs and terms](../../DATA_SOURCES.md)

The [single-chart run](extended.md) keeps the largest component after growth. This experiment retains **many** components from the periodic graph, with one continuous angular coordinate for each. The goal is to cover more of the usable surface without needing a seed on each sheet.

We fix the following comparison before measuring either set of outputs against these targets. We know the volume, previous results on [one disputed connection](contact.md), and component counts and areas from development. We used the public labels on this acquisition in other tests. This is a new evaluation on familiar data.

## Common prediction input

Use acquisition `20250728140407` of PHerc. 139, 9.362 µm. Run both methods on the **same byte array** from the public M7 prediction, native XYZ lower corner (1372, 1722, 4992), upper corner (4828, 5178, 5184) exclusive. The ZYX shape is 192 × 3456 × 3456. The SHA-256 of the uint8 data is `a47f0c41daecd03de66cceb77d4c8d957f1fab89499f8374c0ce1d1cd8b14622`. Both methods use the fixed axis (3100, 3450). No reference, raw CT or ink labels enter either reconstruction.

**HerculeX Trace** uses the [same pilot and 329 outputs](contact.md#reproduce) as our earlier comparison. We keep its own exported grid units even if a grid contains multiple components. The command uses stride 8.

**Scroll Layers** samples 4,096 angles and radii 240–2320 inclusive with unit radial steps, using every second slice. The matched test leaves positions without four input pixels at zero. It has no access to M7 outside the box. We estimate angular motion across six heights and 40-voxel radial windows and use the [periodic graph](turns.cpp). Within a graph each turn must be separated by at least six voxels per revolution in the same angular column. We filter edges and folded cells, split on complete edge-connected quads and require at least 384 cells per output. We mask extra cells that keeping the corner vertices would accidentally create. Output resolution and count can differ from Trace. Area, vertex density, fragmentation and reference intersection are distinct properties.

## Targets and test

Use the [same ray and triangle test as PHerc. 1447](fan-plan.md#external-positions-and-decision-rule). Intersect actual output triangles against 16-voxel segments centered at eligible reference vertices, admitting both normal signs with absolute cosine ≥0.60. Require a complete incident reference cell and a normal of length >0.99 from the masked frame estimate at σ 0.68. Keep positions with 5000 ≤ z < 5176, |x−3100| < 1720, |y−3450| < 1720 and radius strictly between 251 and 2309. Require 1,000 positions per reference.

The [ATLAS-15k revision and license filter](../stack/atlas_eval.py) give 75 eligible patches with **981,392** positions. The 38 registered meshes give 37 eligible references with **123,151** positions. Patches can overlap. No per-method denominator changes are allowed.

1. **Primary outcome.** On each ATLAS patch take the single output grid with the most intersections within two voxels, divided by the number of eligible positions in that patch. Start from all outputs per method. Count missing intersections as failures. Call a lead consistent only if the equal-patch mean is higher and the method wins more than half of all 75 patches. Report ties, losses and the pooled counts.
2. Repeat on the registered meshes. Show single-grid coverage within four voxels, union coverage within one, two, four and eight voxels, and the number with more than 0.05 voxel spread among qualifying intersections within four voxels. Different nearby layers may legitimately contribute.
3. Repeat with the 80 largest grids of each method by combined triangle area, with the grid name breaking ties. This is secondary regardless of which method wins.
4. Keep illustrations separate from the decision rule. Report regions where the method fails. Choosing the best grid after seeing the reference gives attainable coverage. It cannot certify winding identity or tell an annotator which result to open without more evidence.

## Reproduce

From the repository root on Linux, first [prepare the common input and run Trace](contact.md#reproduce). Use the same `INPUT/pilot.npy` and `TRACE` directories below. The scoring program requires Python 3.10+, C++17, enough RAM for the projection and graph, and a cache for public references. It compiles the cylindrical kernels with `--build`. Use a fresh output directory.

```sh
python3 -m pip install -r recto/flow/requirements.txt requests pyarrow imagecodecs pillow
c++ -O3 -std=c++17 -fPIC -shared -DMEASURE_OUTPUT_MESH recto/stack/atlas.cpp -o recto/stack/output_hits.so
python3 -m recto.winding.sweep_test matched --build --pilot INPUT/pilot.npy --trace TRACE --fetch cache --atlas atlas
python3 -m unittest recto.winding.test_sweep recto.winding.test_fan
```

The matched run writes `sweep-all.json`, `trace-all.json`, `sweep-80.json` and `trace-80.json`. These include per-output geometry digests and scores at two and four voxels for each reference.

## Use it outside the test

For the **uncropped** cylindrical region from the same public M7 source, use the separate block command. It samples the full circle at each radius, including positions outside the matched square. The output will differ. This is the command to try for unscored exploration with real TIFXYZ files.

```sh
python3 -m recto.winding.sweep survey --build --fetch cache --start 4992 --blocks 1 --export 5
```

Open the folders under `survey/example-04992` against the native 9.362 µm CT. The compact files in `survey/z04992` keep twice the radius as signed 16-bit integers. Negative values mark gaps. The JSON has each component's start column, row offset and digest. A separate [local M7 root](unroll.md#run-it) is also supported. Block starts must be multiples of 192. Increasing `--blocks` extracts adjacent blocks independently. This command makes no connections between successive blocks.
