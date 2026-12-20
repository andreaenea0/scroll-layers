# Following one papyrus edge

Use an existing TIFXYZ to supply the last good edge. Keep an unmodified copy of the input. The output is a separate patch and includes the seed row.

## Coordinate contract

A prompt contains `seed` and `advance`, each a list of seven XYZ triples. Use absolute level-0 voxel coordinates and space the seeds by 60 voxels of arc along the sheet. Each vector points from the known region toward the continuation, approximately tangent to the sheet and transverse to the rim. Only the direction matters. The CLI also accepts the aliases `points` and `direction` together. `volume_url` is optional when using `--volume`.

The `seed` command interpolates both the rim and the direction derived from the previous line. Both lines must be contiguous over the selected interval. The adjacent samples on each line and the displacement between them must be positive and below 54 voxels. Select a smaller interval if a distant hole intersects either line.

### Match the CT before tracing

A `volume_url` in a prompt or guide file names a native public acquisition. It must be a supported Vesuvius S3 URL. The `seed` and `guides` commands preserve public level-zero URLs from Scroll Layers metadata. For a rim or prompt with VC3D frame metadata, confirm its ID with `--volume-id` and use native units. Unknown scale, conflicting IDs or non-unit coordinate scale stop the job. The mesh grid pitch is a different quantity.

For `trace` and `span`, the simplest way to replay a named scan is to omit `--volume` and use the original `--cache`. Changing to a different public acquisition fails before any fetch. To check a full local copy in another format, pass its path and the populated original cache together.

```bash
scroll-layers trace --prompt example.json --volume local.zarr --cache cache \
  --out output/verified.tifxyz
```

This checks shape, uint8 type and every sampled block against the cached CT in native ZYX order. It reads no network data. Missing or different cached blocks stop the job. The check covers the used blocks and relies on a trusted cache.

When the public cache is unavailable, you can attest a local copy with `--local-copy-of` followed by the exact URL from the input, without `--cache`. This prints a warning and records `operator-declared` in place of `cached-blocks`. Use it only after confirming the volume, level, origin and orientation independently. An unnamed input leaves that check to the operator. Local paths are accepted only from command-line arguments.

For compatibility with VC3D QuadSurface, a valid exported vertex must have positive Z after conversion to float32. X or Y may be zero. On import, Z = 0 excludes the vertex and all incident quads. On export a valid vertex at Z = 0 raises an error. The writer never silently moves it.

### Python

Run after the example in the [README](../README.md). The API keeps all coordinates absolute, even when the CT block has been cropped.

```python
import json
from pathlib import Path
from scroll_layers.trace import trace
from scroll_layers.volume import PublicScan

p = json.loads(Path("example.json").read_text())
scan = PublicScan(p["volume_url"], Path("cache"))
block = scan.window(p["seed"], p["advance"])
patch = trace(block.image, p["seed"], p["advance"], origin=block.origin)
if patch.faces.any():
    print(patch.xyz.shape, patch.faces.sum())
    patch.save("output/from-python.tifxyz", voxel_um=8.64)
```

The voxel size above is specific to the example. `trace` accepts a contiguous or strided 3D uint8 array indexed by ZYX. `origin` is the absolute XYZ position of array element `[0, 0, 0]`. Provide the full local context around the continuation. A manually clipped volume can change the result. The public reader checks the acquisition name and supports native C-order Zarr v2, uncompressed 128³ uint8 chunks, fill value 0 and `/` separators. For other local storage layouts, use the Zarr extra or supply an array directly. Do not silently cast uint16, rescale coordinates or pass a pyramid preview.

### Output

A `Trace` has `xyz` of shape (13, 37, 3), `valid` and `disagreement` of shape (13, 37) and a derived `faces` mask of shape (12, 36). Row zero contains the rim. Every sixth vertex of this row reproduces a seed. Columns advance 10 nominal voxels across the rim, rows 20 along growth. A quad needs all four vertices. Invalid coordinates are −1.

The TIFXYZ writer stages a new directory, rereads every plane and checks the metadata. XYZ are float32, `mask.tif` is uint8 and the two scales are reciprocal grid pitches. Area sums the triangles of retained quads. It can differ from the nominal area of a flat rectangle. For local scans, pass the verified isotropic level-0 pitch to get cm². The CLI records the source CT window digest and prompt in `meta.json`. Review provenance before sharing outputs.

## Why multiple paths help

1. **Follow local texture.** [Six predictors](../scroll_layers/_front.py) advance the same rim on a four-voxel lattice. Four compare opposing chords in the normal plane. Two estimate local orientation from a structure tensor. Each step regularizes the curve and redistributes samples along it.
2. **Choose normal offsets jointly.** A [coupled fit](../scroll_layers/_offset.py) evaluates intensity ridges, anisotropic fiber contrast and changes in the normal profile. It searches offsets out to ±28 voxels on outward paths. A min-sum update in the [C++ kernels](../scroll_layers/kernels.cpp) couples neighboring samples so that a single bright fiber has less influence on the estimated depth.
3. **Check reversibility.** [Project the paths](../scroll_layers/_agreement.py) onto local tangent planes, fuse them and measure discrepancies. Two fresh marches start from seven points at nominal depths 144 and 224 and travel back toward the rim. A layer transition may look smooth going forward yet fail this check. Two sparse profile alignment passes refine the fused surface.
4. **Keep supported geometry.** [CT support](../scroll_layers/trace.py), [four corner Jacobians and six distances per quad](../scroll_layers/_geometry.py) constrain accepted vertices. Keep edge-connected faces attached to the rim. The disagreement limit changes the acceptance mask. It leaves the underlying fit unchanged.

The score is an empirical disagreement measure. It is not a probability. Parallel paths can all make the same mistake on compressed or branching layers. The fiber term can be weak on a damaged face or if the expected orientation is reversed. At a difficult edge, compare the raw slices on either side of the apparent transition and look at the same sheet in consecutive sections. Lower the limit to leave more holes or select a better rim. A perfectly smooth patch, or one with no folded faces, may still need rejection.

## Tests

```bash
python -m unittest discover -s tests -p 'test_*.py'
```

Optional tests use PyArrow from the `benchmark` extra and a local `VC3D_APPRUN` executable. To run the application checks, point that variable at the trusted executable from your own installation. The core library reads and writes files without launching VC3D.
