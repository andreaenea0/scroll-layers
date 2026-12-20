# Recover several missing windings at once

[All results](results.md) · [Paired CT views](panels.md) · [Single-gap diagnostics](checks.md) · [Fixed test plan](protocol.md) · [PHerc. 139 data](../winding/inputs.json) · [PHerc. 1447 data](1447.json) · [Credits and licenses](../../DATA_SOURCES.md)

If only every fourth surface has been traced, can we recover the middle one? This tool fits all three intermediate surfaces together. It takes two registered bounding meshes, a **specified number** of missing sheets and public M7 predictions. It runs on CPU and saves editable TIFXYZ directories. No intermediate mesh enters the prediction.

The middle prediction recovered 37.90% of PHerc. 1447 w060 and a mean of 38.34% on six PHerc. 139 targets within two native voxels. [The test](results.md) includes all runs with low peak counts. Use the outputs for review. The requested count may be wrong.

A separate [check against ATLAS-15k](atlas.md) covers 6,820 positions in the two unnumbered intervals with w060 supplied. Mean agreement within two voxels reached 69.65% for the fitted single layer and 70.38% for local peaks. Both did better there than the one-sided controls.

## Resolve the interior of a coarse triangle

[30 intervals and commands](ridge-results.md) · [Paired fibers and sections](ridge-panels.md) · [Known ink on withheld windings](layer-results.md)

[Refine a single sheet with native CT](ridge-plan.md) · [CPU solver](ridge.py) · [Evaluation](ridge_eval.py)

The `ridge` command triples the grid density on both axes. It retained 608,189 quads after the local orientation and distortion check on the w058–w060 example. Each is a proposal for inspection. A finer grid does not address uncertainty about which winding the two inputs enclose.

## Try it on PHerc. 1447

Use Python 3.10+ and run from the repository root. Start in a new output directory. Set one BLAS thread for more predictable memory and CPU use. The downloads can be substantial. A cache populated using `--fetch` can be reused with `--offline`.

```bash
python3 -m pip install -r recto/flow/requirements.txt
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -m recto.stack.trace 1447 58 62 proposed --missing 3 --controls --fetch cache
```

Open `proposed/layer-2.tifxyz` as a separate review segment in volume **20250521151220**, 8.64 µm. Keep the existing w060 to compare later. The other proposals, `layer-1.tifxyz` and `layer-3.tifxyz`, are closer to the inner and outer input, respectively. All outputs are provisional. A sheet can change identity in a fold.

The report records hashes of coordinates and input profiles, how often the initial estimates collided, the M7 peak histogram and the area of each proposed mesh. If `majority_support` is false, fewer than half of the active rays had at least three qualifying peaks. In three-sheet mode the requested count is imposed. The warning makes a weak count assumption visible. Check it before using any part of the trace.

With a complete local M7 Zarr, add `--m7 /path/to/surface.zarr`. A partial cache is unsafe for this argument. Missing chunks in a complete sparse store are treated as zeros.

### When the middle winding is already available

For a single intervening surface the tool uses the [existing decision rule and solver](../winding/README.md). These two commands use w060 as a known input. Their outputs must be kept separate from the three-sheet test above.

```bash
python3 -m recto.stack.trace 1447 58 60 inner --missing 1 --fetch cache
python3 -m recto.stack.trace 1447 60 62 outer --missing 1 --fetch cache
```

Single-sheet mode produces `review.tifxyz` and a more selective `supported.tifxyz` when the peak test passes. When it fails there is only a report. A target label alone cannot establish that an intervening sheet exists.

## How the three-sheet method works

1. Cast rays normal to the two bounding meshes. Measure the M7 response every native voxel and resample each profile at 65 fractions of its own length.
2. Consider all ordered placements of three layers along that ray. A forward and backward pass sums the weights of compatible assignments. This gives a separate distribution of possible positions for each rank.
3. Share evidence among neighboring profiles **at the same rank**. Repeat five times. Interpret the weights as relative preferences. They have no calibrated probability of correctness.
4. Refine each rank around its strongest mode. If two modes collide, use a joint dynamic program for that profile. Exclude impossible assignments. Smooth the resulting depths lightly and remove severely distorted cells.

Order is enforced at sampled vertices. Faces can still intersect away from those points. Folds can also make the supplied boundaries unsuitable. Check the original CT, rival layers and both ends of a proposed passage.

## Reproduce the comparisons

Use a C++17 compiler on Linux. For the native controls use [this build of VC3D](https://github.com/ScrollPrize/villa/tree/728f25be9a086c530cfaed82836b3da0036dc1db) with an extracted AppRun and a complete local M7 store for the same scan.

```bash
c++ -O3 -std=c++17 -fPIC -shared recto/winding/crossing.cpp -o recto/winding/crossing.so
c++ -O3 -std=c++17 -fPIC -shared recto/winding/distance.cpp -o recto/winding/distance.so
python3 -m recto.stack.vc 1447 58 out 3 native --apprun /path/to/AppRun --m7 /path/to/surface.zarr --fetch cache
python3 -m recto.stack.vc 1447 62 in 3 native --apprun /path/to/AppRun --m7 /path/to/surface.zarr --fetch cache
python3 -m recto.stack.evaluate 1447 proposed 60 --vc native --fetch cache
```

Without a VC3D installation omit `--vc native` to score the three outputs from `trace --controls`. For PHerc. 139 use the same commands with the corresponding scroll number, boundary pair, reference winding, scan and output directories. Its volume is **20250728140407**, 9.362 µm. The evaluation uses complete triangles for distance queries and includes all target vertices, even where nothing was recovered.

## Related observations

[Windcon](https://github.com/praysimanjuntak/windcon/blob/5c100102911d57968d034a42e44c53e40483d9b6/results/winding_inference/other_scrolls/PHerc1447_store_vs_meshes_step1.111.json) reports fewer than two predicted turns on average between the numbered PHerc. 1447 surfaces. [Ghostkit](https://github.com/EconLearn/ghostkit) shows close approaches, a crossing and a stable region. Both are reasons to treat the count as a hypothesis. Our method addresses the geometry of each proposed surface given that count.
