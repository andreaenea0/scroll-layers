# Try a CT correction on an existing trace

A surface can enter the right sheet and still sit several voxels away from the traced depth. That changes which fibers you see. Here the vertical fibers in the center of the reference almost disappear in the GrowPatch view. They reappear after correction. Follow the lower bend in the CT slice to see how little movement it took.

| Registered reference | GrowPatch · 71.02 | After refit · 96.14 |
|:---:|:---:|:---:|
| ![Registered reference on w058-40](../../evidence/refit-w058-40-surface-0.png) | ![GrowPatch on w058-40](../../evidence/refit-w058-40-surface-1.png) | ![Scroll Layers after GrowPatch on w058-40](../../evidence/refit-w058-40-surface-2.png) |
| ![Registered reference section at Z 5740](../../evidence/refit-w058-40-xy-0.png) | ![GrowPatch section at Z 5740](../../evidence/refit-w058-40-xy-1.png) | ![Scroll Layers after GrowPatch section at Z 5740](../../evidence/refit-w058-40-xy-2.png) |

**Replay this example** from the root of the repository with Node.js 20+ on a little-endian machine. No npm dependencies, trained model or VC3D installation are needed for the replay. Use a new destination.

```sh
node recto/demo.cjs out/w058 --fetch
```

[The command](../demo.cjs) unpacks 1,600 approved points and a GrowPatch proposal of 1,600 more. It verifies both, downloads native public CT blocks around the trace, [refits the proposal](../README.md#calibrate-the-depth-on-the-approved-band) and checks the new coordinates. The original points stay fixed. Only the tile addresses go to S3. They indicate the approximate location on the scroll. Allow about 64 MiB for the CT cache.

| Output in `out/w058` | What it contains |
|:---|:---|
| `approved.tifxyz` | The approved strip alone |
| `growpatch.tifxyz` | The same strip plus the original proposal |
| `after/refined.tifxyz` | The two strips after adjusting only the new one |
| `after/result.json` | Amount moved, timing and coordinate digest |
| `ct/` | Reusable native CT blocks |

Compare the second and third surfaces in the PHerc. 139 scan `20250728140407`. The output digest should be `a91d07091d79e5592cd84ab7998d40d9c40994716bf4de82b3398ac028ea791a`. To repeat with the same data and no network, run `node recto/demo.cjs out/repeat --offline out/w058/ct`.

## What changed

We selected `0139_w058__04_extend_side_k40_s40__L0` as a clear improvement among the short **development** cases. The median normal error falls from 2.990 to 1.143 voxels and the share within one voxel rises from 6.06% to 44.94%. The largest displacement is 3.57 voxels or about 33 µm. The angular, black patches come from the masked scan. We show them as sampled. The section is centered at XYZ (4164, 4589, 5740).

### A longer trace with damage

| Registered reference | GrowPatch · 72.88 | After refit · 75.92 |
|:---:|:---:|:---:|
| ![Registered reference on w059-160](../../evidence/refit-w059-160-surface-0.png) | ![GrowPatch on w059-160](../../evidence/refit-w059-160-surface-1.png) | ![Scroll Layers after GrowPatch on w059-160](../../evidence/refit-w059-160-surface-2.png) |
| ![Registered reference section at Z 6517](../../evidence/refit-w059-160-xy-0.png) | ![GrowPatch section at Z 6517](../../evidence/refit-w059-160-xy-1.png) | ![Scroll Layers after GrowPatch section at Z 6517](../../evidence/refit-w059-160-xy-2.png) |

`0139_w059__06_extend_side_k40_s160__L2` covers a 7.6 × 7.6 mm extension. More of the texture returns in the upper left. Both traces still cross a conspicuous dark region near the middle right where the reference shows fibers. The proportion missed or at least half a winding away drops from 13.76% to 11.37%. The median error actually rises from 1.770 to 1.822 voxels. Inspect the damaged area before using it. The XY section is centered at (2764, 2381, 6517).

### When GrowPatch alone is better

| Registered reference | GrowPatch · 96.14 | After refit · 94.04 |
|:---:|:---:|:---:|
| ![Registered reference on w059-80](../../evidence/refit-w059-80-surface-0.png) | ![GrowPatch on w059-80](../../evidence/refit-w059-80-surface-1.png) | ![Scroll Layers after GrowPatch on w059-80](../../evidence/refit-w059-80-surface-2.png) |
| ![Registered reference section at Z 4752](../../evidence/refit-w059-80-xy-0.png) | ![GrowPatch section at Z 4752](../../evidence/refit-w059-80-xy-1.png) | ![Scroll Layers after GrowPatch section at Z 4752](../../evidence/refit-w059-80-xy-2.png) |

`0139_w059__04_extend_side_k64_s80__L1` shows a regression on an already accurate trace. The two XY intersections around (4753, 3648, 4752) are very close. The fraction within one voxel drops from 56.91% to 46.67%. Both traces have full coverage and neither crosses the half-spacing error threshold. A single section can miss an error elsewhere on the patch.

## Data and method

[The CSV](w058.csv) stores public derived data under [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). [Full credits and terms](../../DATA_SOURCES.md) apply. The inputs come from the Vesuvius Challenge PHerc. 139 [winding 58](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0139/segments/20260210000000-w058_2026021020/mesh/20260210000000-on-20250728140407-9.362um-t2.tifxyz/meta.json), the matching M7 surface prediction and normal grids, [VC3D GrowPatch](https://github.com/ScrollPrize/villa/releases/tag/vc3d-archive-latest-454931750) and [Mihajlo Nestorović’s benchmark](https://github.com/nestorvfx/RectoLocalScrollSolvers/tree/54435f432b755469c4214105037507f667dd18f9). The complete held-out reference for this extension is absent from the CSV. Its XYZ triples are in row order over rows 52–91 and columns 12–91 inclusive, zero-based on the 144 × 144 grid. The first 40 columns in each row are approved coordinates and the next 40 are the fine-grid GrowPatch proposal. All other entries are empty. The trial uses `right 40`.

The panels show the reference, original proposal and revised surface in the same grayscale window from 36 to 178. The view above each cross-section samples the central CT surface over the final 12 approved columns and the entire new strip. The XY crop covers 216 × 128 native voxels enlarged 2× with nearest-neighbor sampling. Each line is a mesh intersection. The plane passes through the reference at the middle row and the smaller of half the target width or 32 columns into the new area, rounded to the closest voxel. The reference is used for evaluation and display only. These images show geometry and fiber texture. They carry no claim of ink detection or a new reading.
