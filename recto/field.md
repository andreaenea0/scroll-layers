# Testing the native VC3D grid across seven scrolls

**Question.** Does the depth correction increase the fraction of a new edge that agrees with a separate reference to within two voxels when both input and output are on the tracing grid? We fixed [25 input strips and their digests](field.json) before scoring. The mesh spacing is 20 voxels. These are additional tests of the existing [persistent correction](https://github.com/andreaenea0/scroll-layers/tree/881cc04b647ea64b4d121aefd7c4fffceffb7709/recto). Its parameters and fitting code are unchanged. The new [scan list](scans.json) lets the command read CT directly for each volume.

| Key | Scroll | Scan | Voxel (µm) | Reference | Native windows |
|:---|:---|:---|---:|:---|---:|
| `139` | PHerc0139 | [20250728140407](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0139/volumes/20250728140407-9.362um-1.2m-113keV-masked.zarr/0/.zarray) | 9.362 | [Mesh](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0139/segments/20251226000000-w055_2025122611/mesh/20251226000000-on-20250728140407-9.362um.tifxyz/meta.json) · [M7](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0139/representations/predictions/surfaces/20250728140407-surface-20260413222639-surface-m7-L0-th0.2.zarr/0/.zarray) | 4 |
| `211` | PHerc0211 | [20250821151803](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0211/volumes/20250821151803-9.362um-1.2m-113keV-masked.zarr/0/.zarray) | 9.362 | [Mesh](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0211/segments/20261028201525-crop1711-lines123-v9/mesh/20261028201525-on-20250821151803-9.362um.tifxyz/meta.json) · [M7](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0211/representations/predictions/surfaces/20250821151803-surface-20260413222639-surface-m7-L0-th0.2.zarr/0/.zarray) | 4 |
| `343` | PHerc0343 | [20250521140437](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0343/volumes/20250521140437-8.640um-1.2m-116keV-masked.zarr/0/.zarray) | 8.64 | [Mesh](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0343/segments/20261007213123-concat_w047-w048_R5B2_z9500-11000/mesh/20261007213123-on-20250521140437-8.64um.tifxyz/meta.json) · [M7](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0343/representations/predictions/surfaces/20250521140437-surface-20260413222639-surface-m7-L0-th0.2.zarr/0/.zarray) | 4 |
| `800` | PHerc0800 | [20250521135224](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0800/volumes/20250521135224-8.640um-1.2m-116keV-masked.zarr/0/.zarray) | 8.64 | [Mesh](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0800/segments/20251028213516-auto_grown_20251028213516907/mesh/20251028213516-on-20250521135224-8.64um.tifxyz/meta.json) · [M7](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0800/representations/predictions/surfaces/20250521135224-surface-20260413222639-surface-m7-L0-th0.2.zarr/0/.zarray) | 1 |
| `814` | PHerc0814 | [20250804134230](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0814/volumes/20250804134230-9.362um-1.2m-113keV-masked.zarr/0/.zarray) | 9.362 | [Mesh](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0814/segments/20260226000000-46527_2um_try2/mesh/20260226000000-on-20250804134230-9.362um.tifxyz/meta.json) · [M7](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0814/representations/predictions/surfaces/20250804134230-surface-20260413222639-surface-m7-L0-th0.2.zarr/0/.zarray) | 4 |
| `1447` | PHerc1447 | [20250521151220](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc1447/volumes/20250521151220-8.640um-1.2m-116keV-masked.zarr/0/.zarray) | 8.64 | [Mesh](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc1447/segments/20260928183144-w060/mesh/20260928183144-on-20250521151220-8.64um.tifxyz/meta.json) · [M7](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc1447/representations/predictions/surfaces/20250521151220-surface-20260413222639-surface-m7-L0-th0.2.zarr/0/.zarray) | 4 |
| `306B` | PHerc0306B | [20250521133212](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0306B/volumes/20250521133212-8.640um-1.2m-116keV-masked.zarr/0/.zarray) | 8.64 | [Mesh](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0306B/segments/20261028110559-w074own_touchup_V5Rc/mesh/20261028110559-on-20250521133212-8.64um.tifxyz/meta.json) · [M7](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0306B/representations/predictions/surfaces/20250521133212-surface-20260413222639-surface-m7-L0-th0.2.zarr/0/.zarray) | 4 |

## Test fixed before scoring

Select windows independently in each registered mesh with [the upstream selector](https://github.com/nestorvfx/RectoLocalScrollSolvers/blob/54435f432b755469c4214105037507f667dd18f9/surfnet/eval/cases.py). Reset the NumPy generator before each mesh. Ask for up to four disjoint 32 × 32 windows. The selector found one on PHerc. 800. Each selected block is valid under a two-step binary erosion. Supply only the first 12 columns to VC3D. Hold out the other 20. This gives 384 supplied and 640 target positions per window, 16,000 targets altogether. Earlier work used some of these meshes. These are new extension tasks on public data. In particular, some of the source meshes were automatically grown. Agreement with them does not prove which physical sheet is correct.

The primary outcome is the **fraction of all target positions covered within two voxels of the reference in the normal direction**. Give each window equal weight. Compare FoldBridge with that same FoldBridge proposal followed by `revise.cjs --carry`. A missing position earns no credit. A failed run gets zero for the affected method. Retain all windows. Also report per-scroll outcomes, coverage and the number of cases improved, tied and reduced.

## Reproduce a window

Use the [benchmark checkout and environment](refit.md#reproduce-one-trial-or-the-full-set) with the public mesh from the table. The `reference` and `m7` fields in [field.json](field.json) are relative to the Vesuvius Challenge open bucket. Set `REF` to a local copy of the mesh, `M7` to the corresponding prediction Zarr path, `ID` to the scan key and `INDEX` to the zero-based window number. Use a fresh directory per window. Here is the full input selection.

```python
import os, numpy as np
from surfnet.common import tifxyz
from surfnet.eval.cases import place_blocks
P, V, _ = tifxyz.read(os.environ["REF"])
origins = place_blocks(V, 32, 4, np.random.default_rng(20261220))
r, c = origins[int(os.environ["INDEX"])]
tifxyz.write("before", P[r:r+32, c:c+12], V[r:r+32, c:c+12], {"scale": [0.05, 0.05]})
```

With the [December 18 VC3D build](foldbridge.md#reproduce) and `LAYERS` pointing to Scroll Layers, run the following.

```sh
vc_extend_edge --input before --output walked.tifxyz --normals-volume "$M7" \
  --sides right --cells 10 --rounds 2 --threads 1 --walk-mode foldbridge --foldbridge-preset m7
node "$LAYERS/recto/revise.cjs" "$ID" before walked.tifxyz right revised --fetch ct-cache --carry
```

Score on the original grid using the same `P, V, r, c` as above. The tangential coverage tolerance is the evaluator's default of three voxels. A window is a rectangle in the mesh chart, so the exact physical area varies.

```python
import torch
from surfnet.infer.surface import normals
from surfnet.eval.score_gpu import score_surface
N = normals(torch.as_tensor(P, dtype=torch.float64), torch.as_tensor(V, dtype=torch.bool), None).numpy()
box = np.s_[r:r+32, c:c+32]
S = np.zeros((32,32), dtype=bool)
S[:,12:] = True
for path in ("walked.tifxyz", "revised/review.tifxyz"):
    Q, valid, _ = tifxyz.read(path)
    out = score_surface(P[box], N[box], V[box], V[box], S, Q, valid, device="cpu")
    hit = out["covered"][S] & (np.abs(out["error"][S]) <= 2.0)
    print(path, int(hit.sum()), int(S.sum()))
```

[Use the same workflow on your own traces](native.md) · [Data, attribution and reuse](../DATA_SOURCES.md)
