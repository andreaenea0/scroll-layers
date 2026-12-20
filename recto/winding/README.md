# Trace between two windings

[The problem](https://github.com/ScrollPrize/villa/issues/1547) · [Test design](protocol.md) · [Exact inputs](inputs.json) · [Licenses](../../DATA_SOURCES.md)

What could go between w045 and w047 of PHerc. 139? This CPU tool starts from two registered surfaces, checks for a separated layer in the public M7 prediction and returns an editable TIFXYZ in the 9.362 µm CT frame. If the evidence is weak it declines the entire interval. It never uses the published w046 to produce this candidate.

**Use this as a separate review layer.** Existing meshes can overlap at their ends. A ray can meet the wrong face or the two sides of one sheet. A continuous fitted surface can still follow the wrong sheet. The software has no mechanism to certify winding identity.

The [inventory survey](catalog.md) compares all 36 consecutive pairs and the neighboring problem around w041 and w042. The [fine scan check](fine.md) tests the proposal in a different acquisition, including a deliberate shift and a separate check inside the triangles.

**For a partial interval** try the [regional command](regional.md). It can keep detached patches even when the global peak test fails. See the [three-scan assessment](regional_scan.md) of the proposal between w049 and w051, including a check against 38 published grids.

## Inspect the proposal without running the solver

[Full results](results.md) · [CT overlays and surface views](panels.md) · [Complete test records](geometry.json) · [Independent scan checks](physical.json)

1. Download the [review ZIP](https://raw.githubusercontent.com/andreaenea0/scroll-layers/main/recto/winding/ph139-45-47-review.zip) or [stricter ZIP](https://raw.githubusercontent.com/andreaenea0/scroll-layers/main/recto/winding/ph139-45-47-supported.zip) and extract the directory ending in `.tifxyz`. The stricter surface is a subset.
2. In a separate working copy of the `20250728140407` volume, load the directory as an additional segment. Leave the existing identifiers and approved surfaces intact.
3. Compare it with the original CT around XYZ (4368, 2881, 4788), (3602, 4460, 5357) and (1692, 3987, 6079). Then follow the sheet into and out of each region. Check ambiguous contacts and the two ends before accepting any stretch.

The VC3D `vc_tifxyz2obj` converter with `--keep=100 --no-inpaint` exported 93,547 vertices and 182,518 triangles from the review mesh, and 84,984 vertices and 158,890 triangles from the stricter mesh. The largest nearest-vertex difference in either direction was below 0.000001 voxel. This checks file compatibility only.

| ZIP | SHA-256 |
|---|---|
| Review | `d4fafa3730eab973e2000f5fc8457e210d4ac6eee776d8a1472095e483d8a4e4` |
| Stricter | `4681b0981584ac3a4bc18d0dd71c00364ee05bef8fd6ef2244b1094ef067d56a` |

## Reconstruct the interval

Run from the repository root with Python 3.10+ and a new output directory.

```bash
python3 -m pip install -r recto/flow/requirements.txt
python3 -m recto.winding.restore 45 47 proposal --fetch cache
```

This downloads the two public TIFXYZs and the intersecting M7 chunks, 1,939 chunks in our run. The same cache works with `--offline cache`. If you already have the complete M7 store, add `--m7 /path/to/surface.zarr`. A partial cache must **never** be passed as a complete store because absent chunks in a complete sparse Zarr are zeros. The tool checks the registered mesh hashes and Zarr metadata. Output rounding can depend on numerical libraries.

Open the two TIFXYZ directories separately with the PHerc. 139 volume `20250728140407`. Keep the registered inputs unchanged. A rejected interval has a report and no meshes. The 45–47 run gave the following results.

| File in proposal | Points | Complete quads | Area | What to inspect |
|---|---:|---:|---:|---|
| `review.tifxyz` | 93,547 | 91,259 | 34.72 cm² | The larger hypothesis including weaker bridges |
| `supported.tifxyz` | 84,984 | 79,445 | 30.24 cm² | Points also near a locally consistent M7 peak |
| `report.json` | | | | Gate counts, connected components, area and coordinate digests |

86,677 of 94,128 active rays had a prominent internal M7 peak. These areas count the generated mesh, including any overlap with existing work. They are **not verified new area**. The stricter surface is a subset, so the areas must not be added.

## What changes

The lower grid supplies the sampling coordinates. For each vertex, we average the flanking grid normals and intersect the resulting ray with a bilinear patch on the upper grid. We sample the public M7 prediction at native voxel steps in 3D. A two-sided prominence test checks for a response separated from both flanks.

For accepted intervals, the solver pools the response at 49 fractions of each local gap instead of at fixed physical depths. It balances this response against a broad midpoint preference, interpolates around the winning sample and smooths uncertain fractions more strongly. The 0.4 voxel offset was chosen in development. It removes vertices of inverted or heavily distorted cells, dangling points and small components. The stricter mesh also requires a separated peak within three voxels and a local peak-support fraction of at least 0.55. No manual points, ink information or hidden middle mesh enter this computation.

## Reproduce the comparison

Use a C++17 compiler on Linux for the distance calculation. The reconstruction command above needs no compilation. The example runs the fixed test set with the two inexpensive controls. Use the same commands with `development` for the seven tuning examples. Choose a new output path on each run.

```bash
c++ -O3 -std=c++17 -fPIC -shared recto/winding/distance.cpp -o recto/winding/distance.so
python3 -m recto.winding.evaluate test removals --fetch cache
python3 -m recto.winding.evaluate negative adjacent --fetch cache
```

For the native one-sided controls, use the [VC3D build](https://github.com/ScrollPrize/villa/tree/728f25be9a086c530cfaed82836b3da0036dc1db) with the full M7 store and its extracted AppRun. The wrapper uses symbolic links to expose only Zarr keys to the legacy loader. It leaves the original store intact.

```bash
python3 -m recto.winding.vc test native --apprun /path/to/AppRun --fetch cache --m7 /path/to/surface.zarr
python3 -m recto.winding.evaluate test compared --fetch cache --m7 /path/to/surface.zarr --vc native
```

## Prior work

[nerln's August report](https://github.com/ScrollPrize/villa/issues/1547) and [vesuvius-ladder](https://github.com/nerln/vesuvius-ladder) identified the duplicate and evidence of an intervening layer. We reproduced the exact count on the **original** grids. Cropping four cells from each edge of w046 leaves 89,503 of 109,823 valid points identical to w045 and 20,320 changed. Other independent diagnostics include [winding-audit](https://github.com/RhudeJJJJ/winding-audit), [winding-model-eval](https://github.com/damsolanke/winding-model-eval) and [the Ghostkit report](https://github.com/ScrollPrize/villa/issues/3060). Those findings motivate a reconstruction test. Our output uses the separate public T2 versions of w045 and w047.
