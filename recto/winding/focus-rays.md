# Does the exported sheet meet the intended surface?

A complete run from a public scan URL and an integer XYZ produced a single connected TIFXYZ, CT stack, support mask, sparse CT project and [Reader V4](https://huggingface.co/domenicor046/reader-v4) map on each of three rolls. The evaluator reopened those files and intersected the **exported triangles** with rays normal to the reference surface. It also checked the CT block hashes, stack dimensions and central CT plane. No extra point was supplied.

[Try it](ink-phase.md#open-a-patch-from-a-vc3d-scan-url) · [Measurements and grid hashes](focus-rays.json) · [Projection code](focus_rays.py) · [Geometry tests](test_bridge.py)

| PHerc. | CT blocks | Grid vertices | Hits / all sites | Ink hits / positives | Largest connected region | Adjusted AP |
|---|---:|---:|---:|---:|---:|---:|
| 9B | 64 | 51,014 | 53,665 / 57,504 (93.32%) | 17,142 / 17,650 (97.12%) | 4.915 mm² | 0.40119 |
| 500P2 | 80 | 45,209 | 133,247 / 170,261 (78.26%) | 29,143 / 33,489 (87.02%) | 10.342 mm² | 0.66623 |
| 841 | 100 | 57,026 | 151,912 / 162,854 (93.28%) | 29,530 / 30,720 (96.13%) | 13.960 mm² | 0.65031 |

**9B is a warning.** A sheet can come close to almost all annotated ink and still rank ink poorly against background. No human legibility test was performed. The reference covers only part of the predicted material. It cannot tell us the precision of the rest of the patch.

## What was scored

These are application checks on familiar material. We rounded the three original simulated marks to integer XYZ and centered a regular 448³ CT box at each point. We used the default M7 release and stability check for 500P2 and 841, and CT alone for 9B. Both stability checks retained the central result. We included all known [HTC682](https://github.com/HTC682/ink-in-3d/tree/e6c80d47f83d19d056ad8aad7da31a146c3afa03) reference vertices at least 16 voxels inside the box. **The denominator and correspondence differ** from the [full-panel experiment](ink-phase-results.md).

Follow the [fixed geometry rules](core-peel.md#decision-rule) with either orientation accepted. A hit requires an intersection within four voxels, absolute cosine at least √0.5 and no ambiguity or grazing inside ±6. Connected area counts linked quads on the reference. For ink, bilinearly sample the unmodified V4 output at twice the triangle's grid coordinates. Require interpolated support above 0.99999. Adjusted AP is average precision among readable hits multiplied by the fraction of all labelled ink reached there. Coverage in the table is measured before the support check. The restriction dropped 0, 10 and 252 sites respectively. The experiment does not identify the physical recto face.

## Reproduce

Follow the [one-mark URL commands](ink-phase.md#open-a-patch-from-a-vc3d-scan-url) for 841 and 9B, then add 500P2. From the repository root on Linux with a C99 compiler, run

```sh
url='https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0500P2/volumes/20250820143440-9.362um-1.2m-113keV-masked.zarr'
python3 -m recto.winding.ink_phase_focus "$url" review-500 \
    --xyz '1657,1929,5692' --cache cache --fetch --stability --v4 --threads 1 --project
cc -std=c99 -O3 -ffp-contract=off -fPIC -shared recto/winding/rays.c -o recto/winding/rays.so -lm
python3 -m recto.winding.test_bridge --scale
python3 -m recto.winding.focus_rays PHerc0841 review-841 --cache cache --fetch
python3 -m recto.winding.focus_rays PHerc0500P2 review-500 --cache cache --fetch
python3 -m recto.winding.focus_rays PHerc0009B review-9b --cache cache --fetch
```

The [C intersection code](rays.c) and [Python wrapper](bridge.py) were checked against independent linear solves on 800 synthetic rays through 260 triangles, with 669 hits. Tests cover seams, near ties, overlaps, missing vertices, reversed orientation, broken strips and a 294,912-site synthetic panel. Use a freshly built shared library.

Data credit to [Angelotti et al. and the Vesuvius Challenge](https://scrollprize.org/data#how-to-cite), [HTC682 and the label contributors](https://github.com/HTC682/ink-in-3d/blob/e6c80d47f83d19d056ad8aad7da31a146c3afa03/SOURCES.md). See [sources and licenses](../../DATA_SOURCES.md). Code under MIT and numerical derivatives under CC BY-NC 4.0. No imagery, weights or XYZ grids redistributed.
