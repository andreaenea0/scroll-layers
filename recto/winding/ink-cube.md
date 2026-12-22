# From a raw CT cube to 3D ink scores

Give the predictor one **256 × 256 × 256 uint8** crop. With [the axis-free option](ink-panels.md), that is the only input. The original, faster mode also takes the displacement from the scroll axis at the center. It returns one float32 score per voxel in the same frame. It needs no seed, surface model, previous result, ink label or registered segment. At 9.366 μm the crop spans 2.398 mm.

[Generate the review](#inspect-an-ome-zarr-volume-and-mark-locations-in-vc3d) · [Open VC3D](#open-a-new-vc3d-project-with-the-score-already-attached) · [Overlay on the full scan](#show-the-score-over-the-original-ct-in-vc3d) · [Results on all 60,213 points](ink-841.md) · [Depth and transfer test](ink-profiles.md)

[**Search a larger or smaller box in a local scan**](ink-region.md) to blend multiple crops directly into one VC3D overlay.

## Quick check on PHerc. 841

Use a fresh Python 3.12 environment. Install the pinned [Villa](https://github.com/ScrollPrize/villa/tree/728f25be9a086c530cfaed82836b3da0036dc1db/vesuvius) sources on the Python path. Run from the Scroll Layers root on Linux. We tested on CPU with two PyTorch threads and bfloat16 autocast. On CPUs without native bfloat16 this can be slow. For local cube prediction and the Ink Hunt demo, try [the float32 switch](hunt-demo.md#cpus-without-fast-bfloat16).

```sh
python3 -m pip install torch==2.10.0 torchvision==0.25.0 --index-url https://download.pytorch.org/whl/cpu
python3 -m pip install -r recto/winding/ink-requirements.txt
python3 -m recto.winding.ink_setup villa-reader
export PYTHONPATH="$PWD/villa-reader${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2
python3 -m unittest recto.winding.test_ink_cube
python3 -m recto.winding.ink_841 check --fetch cache --weights cache/argus-v3.pth --check-dense
```

The [setup command](ink_setup.py) fetches 38 public Python files directly from Villa and checks each digest. Use a fresh environment without another installed copy of the `vesuvius` package. The minimal source tree skips the top-level data manager and its unrelated dependencies. After setup the source tree can be used offline.

The check fetches the pinned model (~273 MB), umbilicus, public w00 reference files and CT chunks. It reconstructs a full development cube at z,y,x = (14208, 4032, 3456) and checks 33,734 trilinear queries against the lazy computation to tolerance 10⁻⁶. Scores cover all 16,777,216 voxels, including the boundary. The check writes a numerical report. We verified zero discrepancy on two separate CPU environments, including a clean source download with this setup. Use a new output directory each time.

### Inspect an OME-Zarr volume and mark locations in VC3D

The [volume command](ink_volume.py) keeps the CT and predicted score at exactly the same voxel indices. It also suggests up to 12 high-response locations for inspection. After the CPU setup, try the same PHerc. 841 cube with no reference mesh or label downloads.

```sh
python3 -m recto.winding.ink_volume review --demo-841 --fetch cache --weights cache/argus-v3.pth
```

Open `review/cube.ome.zarr` in a viewer that supports OME-Zarr 0.4. Toggle **Raw CT** and **Argus v3 score**. Start at a point in `peaks.csv`. Use the local columns for the cropped array and the first x, y, z columns in the original scan. Follow both sides of the response in successive XY slices before placing a surface anchor.

- For optional point markers in VC3D, open an **isolated copy** of the matching volume, acquisition `20250821151531` for the demo. Load `review/review.json` as a point collection. Loading can replace existing annotations. These are native XYZ voxel coordinates. Check where the sheet actually is before using one with [Ink Trace](ink-trace.md) on raw CT or the [M7 tracer](disk.md).
- Each point is a maximum after Gaussian smoothing with σ = 1.35 voxels, within a 13³ neighborhood. The smoothed score must be at least 0.5. We exclude the outer 16 voxels on each side and keep points at least 32 voxels apart. If none pass, the CSV contains just a header and there is no point collection. The filter only selects inspection locations. It leaves all scores unchanged.
- The volume contains two float32 channels in c,z,y,x order, chunked 1 × 64 × 64 × 64. CT values retain the original 0–255 scale. Scores are in [0,1]. The NGFF transform places local index zero at the physical scan offset in micrometers. The channels have separate display windows.
- The 12 demo markers are suggestions. High responses can arise from an adjacent sheet, echoes or false detections. No transcription or reading accuracy is implied.

For a **local full-resolution Zarr array** in uint8 z,y,x order, pass the path to the array itself. Give its crop origin, voxel pitch and displacement from the scroll axis. These example arguments refer to the same scan and location. To use a 256³ uint8 NumPy crop instead, replace `--zarr-array scan.zarr/0` with `--cube cube.npy` and retain the original scan coordinates.

```sh
python3 -m recto.winding.ink_volume local-review --zarr-array scan.zarr/0 \
  --origin 14208 4032 3456 --pitch 9.366 \
  --radial 0.6564557002793346 0.7543645760312241 --weights cache/argus-v3.pth
```

**Check.** We reopened the exported demo through Zarr, confirmed all 16,777,216 CT values, checked each marker against the CSV and verified the physical transform. The score channel matched the lazy calculation exactly at 33,734 trilinear queries. This validates the arrays and coordinates. See the separate [VC3D project check](#open-a-new-vc3d-project-with-the-score-already-attached) below. Run `python3 -m unittest recto.winding.test_ink_volume` for the synthetic round trip.

### Open a new VC3D project with the score already attached

After creating the review, use an executable Linux VC3D AppImage with Agent Bridge v2. This opens a separate viewer in a fresh project. The CT remains the base volume and the score is a magenta overlay. Lower the opacity to zero to see the CT alone.

```sh
python3 -m recto.winding.ink_view review local-review --appimage /path/to/VC3D.AppImage
```

- **Coordinates in this project are local**, 0 to 255 along each axis. Use the local columns in `peaks.csv`. Add the XYZ offset in `local-review/coordinates.json` before using points on the full scan. The native `review.json` markers belong to the full scan.
- Keep the new directory together. Reopen `local-review/ink-cube.vcproj` and select `ink.zarr` under Overlay volume if needed. Use `--offscreen` for a display-free project creation and attachment check. An extracted `AppRun` can replace the AppImage. A standalone executable uses `--vc3d /path/to/VC3D`.
- The [launcher](ink_view.py) starts its own VC3D process with a private local [Agent Bridge](https://github.com/ScrollPrize/villa/blob/f7756c758c450880389ca0e48acc0d3a95b43099/volume-cartographer/apps/VC3D/agent_bridge/SPEC.md) and isolated settings. It checks the process ID and protocol, creates a new project and object store, attaches the scalar overlay and checks that the original CT is still active. The command waits for the new window to close. Existing projects and annotation stores are left alone.
- We tested the PHerc. 841 demo **offscreen on VC3D f7756c7**. The project reopened in a second process with the CT active and its own writable store available. Changing the overlay opacity from 0 to 0.6 changed 130,084 pixels by more than three intensity levels in at least one channel of a 396 × 341 XY view. Returning to opacity 0 restored the original view exactly. This checks the display path separately from the numerical overlay test below.

To start with the predicted sheet already loaded and selected, see [Open CT, ink and editable surfaces in VC3D](ink-store.md). This option requires the pinned Linux build and an additional one-time compile.

### Show the score over the original CT in VC3D

Convert an existing review to a sparse, single-channel Zarr overlay. This takes no inference and does not load or edit any point collection. For the PHerc. 841 demo above run

```sh
python3 -m recto.winding.ink_overlay review ph841-ink.zarr
```

1. In a VC3D project with **PHerc. 841, acquisition 20250821151531**, keep the native CT active. Use **File → Attach Volume** and select the new `ph841-ink.zarr` folder. An optional tag is `role:overlay`. Attaching adds a reference to the project. Keep the folder in place.
2. Select this volume as an **overlay**. Use intensity as alpha, a contrasting color, opacity around 0.6 and a display window from 1 to 255. Enter **3584, 4160, 14336** in the XYZ Focus field, or use one of the absolute positions in `review/peaks.csv`. Toggle the overlay while stepping through XY slices. Leave the CT as the base volume.
3. For other local reviews, pass the matching native uint8 ZYX array using `--scan /path/to/scan.zarr/0`. The converter checks every raw CT voxel against the original review before writing. It refuses to overwrite an existing destination.

The [converter](ink_overlay.py) stores a plain Zarr v2 array at `0` with the full native scan shape and fills only the chunks intersecting the review. This works in voxel coordinates even when the CT lacks physical transforms. A black value of 0 means unmeasured. Use (byte − 1) / 254 for measured values. The original float32 scores in the review remain available for numerical work. Read small slices only. Materializing the full array in memory could require more than a terabyte.

#### Check the placement with Volume Cartographer

We ran the [official renderer](https://github.com/ScrollPrize/villa/tree/f7756c758c450880389ca0e48acc0d3a95b43099/volume-cartographer) from the Linux VC3D AppImage dated November 3, 2026. **912,384 of 912,384 pixels matched exactly**. The [check](ink_overlay_check.py) writes a flat TIFXYZ sampling grid with pixel centers at integer scan positions, renders 11 planes at 29-voxel intervals and checks 288 × 288 pixels on each. Nine planes cut through the measured region. Two outside it were entirely zero. This tests placement and the renderer. An exact match here says nothing about whether a particular high score represents ink.

```sh
python3 -m recto.winding.ink_overlay_check review ph841-ink.zarr --appimage /path/to/VC3D.AppImage
```

An extracted `AppRun` also works. Alternatively use `--renderer /path/to/vc_render_tifxyz`. The overlay has no physical scale transform, so the renderer can warn about unknown physical units. All sampling here is in native voxels. See also the [viewer placement rules](https://github.com/ScrollPrize/villa/blob/728f25be9a086c530cfaed82836b3da0036dc1db/volume-cartographer/apps/VC3D/volume_viewers/ViewerSampling.cpp#L156-L194).

On the demo, the array has shape (19400, 7703, 7703) and native origin (14208, 4032, 3456) for the measured crop, in ZYX order. All 16,777,216 encoded measurements were in the expected region, with a two-voxel shell of zeros around it. The maximum absolute quantization error was 0.001969. All 64 raw 64³ chunks matched the expected C-order bytes. The data occupy 16 MiB plus metadata. A [separate test](test_ink_overlay.py) checks a crop offset from the chunk grid on all three axes.

### Your own crop

```sh
python3 -m recto.winding.ink_cube cube.npy scores.npy \
  --radial 0.6564557002793346 0.7543645760312241 --weights cache/argus-v3.pth
```

Replace the example radial values with **center y minus axis y, center x minus axis x**, in that order. Interpolate the axis at the center z, in the coordinates of the input scan. Only the direction matters. Use a nonzero vector. Both arrays are in z,y,x order. Add `--fetch-weights` if needed. The predictor verifies the [Argus v3](https://huggingface.co/ruiconte/argus-v3/tree/dc8eaad65adda3722a8c57d93fb5cb98811e845b) SHA-256 and loads it with `weights_only=True`. The output is a ranking score, sensitive to the local context.

## What changes inside the cube

We follow the idea of [Bridge](https://github.com/ericnyt/vesuvius-3d-recto-stos/tree/c322b77e830dde5fef8e264a37d8a7601706ea9f) by ericnyt of integrating normals, rendering local layers and applying a frozen reader. We use its public umbilicus and the same reader as its stock PHerc. 841 comparison. The following implementation is independent.

1. [Estimate one depth field](ink_field.py). Measure structure tensors at two phases of a four-voxel lattice. Choose a common frame using the principal eigenvector of a coherence-weighted sum of outer products. Orient by the radial hint. In weak regions move the local normal toward the common direction.
2. **Let the spacing change.** For signed normals n, integrate edge targets from w n with a free-boundary cosine solver and a squared Laplacian penalty of 0.35. Start at unit spacing. Alternate five solves with the local update w = clip(0.28 + 0.72 n · ∇φ, 0.5, 1.8) between solves, in lattice units. This allows nearby surfaces to converge and diverge. The field has zero mean.
3. **Invert the field in the common frame.** Solve for a height every four depth units, smooth with support-aware weights, interpolate to voxel pitch and estimate new normals. Each level gives [one 17-plane render](ink_field.py) from +7.5 through −8.5 voxels. Only in-crop data enter the render. [Normalize](ink_argus.py) using the median and median absolute deviation across valid stacks, clip intensities at percentiles 0.5 and 99.9 and zero unsupported stacks after normalization.
4. **Read back into the original volume.** [Interpolate](ink_cube.py) two adjacent score maps at every voxel using its coordinates in the common frame and its continuous depth. There is no peak suppression. If a level has insufficient support it contributes zero. The choice of levels, extent of each render and normalization are functions of this crop alone.

A single height per ray can fail across folds. Sign assignment can fail near the axis. Looking at adjacent levels can spread a high value over more than one sheet. Tests on registered patches cannot establish that predicted text is readable, or show whether a high value on a nearby sheet is real ink.

## Fixed evaluation

We chose the sign, normalization and continuous interpolation during development on **w00**. We inspected grid locations, masks and counts for all three segments. The other two segments have no model scores from this pipeline at the time of this plan. Keep them separate as a test of transfer within PHerc. 841. They are public and belong to the same scroll. We trained no model. The [checkpoint author](https://huggingface.co/ruiconte/argus-v3/blob/dc8eaad65adda3722a8c57d93fb5cb98811e845b/README.md) reports excluding PHerc. 841 and 1447 from both training and selection.

The [scorer](ink_841.py) implements the public [Villa PR #2877](https://github.com/ScrollPrize/villa/pull/2877) protocol for the native 9.366 μm CT. The PR is a research proposal. Compare to the [published stock scores](https://github.com/ericnyt/vesuvius-3d-recto-stos/blob/c322b77e830dde5fef8e264a37d8a7601706ea9f/eval/pr2877_pherc0841_exact.json) from ericnyt's Argus v3 run. These are external figures, without a matched runtime comparison.

| Segment suffix | Points | Ink | Bridge at point | Bridge band max |
|---|---:|---:|---:|---:|
| w00, development | 30,905 | 7,432 | 0.70013 | 0.81793 |
| 144552896 | 18,750 | 6,114 | 0.78754 | 0.83798 |
| 174252405 | 10,558 | 2,495 | 0.76329 | 0.77906 |
| Equal segment mean | 60,213 total | 16,041 total | 0.75032 | 0.81166 |

- Use the six fixed 104 × 104 tiles, both defined meshes, and the intersection of validation and supervision on the public 20260918 labels. Register mesh grid centers by the half-cell rule. Query the native volume along the registered normal at offsets −4 through +4, inclusive.
- Use [every intersecting crop](ink_tiles.py) on the global stride-192 grid. Trilinearly sample each predicted cube at the query locations, clamping to its boundary. Blend those values with separable tent weights clipped to [0.001, 1]. Keep all points, including zeros. The default computes only the complete leaves required by the eight voxel corners at each query. The `--dense` mode predicts full cubes before querying.
- Report ROC AUC at offset zero and for the maximum across the nine blended scores. Use half credit for ties. Give each segment the same weight for both means. Report AP, per-tile results and per-offset AUC too. Lower numbers on a single tile still count.
- Check localization separately at ±45, ±92.5 and ±140 μm along the same normals, including the fraction at or above 0.5 for ink-positive origins and the residual contrast between ink and background origins within each tile. Offsets can land on real ink. This measures the persistence of a pattern. It cannot identify false positives on neighboring sheets. The six probes do not enter either AUC.

```sh
python3 -m recto.winding.ink_841 scores --fetch cache --weights cache/argus-v3.pth
```

Add `--segment 0`, `1` or `2` for one case. Switch to `--offline cache` after populating the cache. Use `--dense` for the much slower full-cube path. Times exclude model loading and downloads. [Data and model credits](../../DATA_SOURCES.md#ink-from-raw-ct-crops).
