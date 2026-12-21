# Ink ranking from a point on five scrolls

[Disk estimator](disk.py) · [CT sampling](disk_ct.py) · [Scoring code](disk_reader.py) · [Annotation sources](strokes-plan.md#sources)

## Get a CT stack

With the [Disk setup](disk.md#extract-a-review-disk), supply an XYZ coordinate on a layer of interest. For example, on PHerc. 139 run

```sh
python3 -m recto.winding.disk_point demo --xyz 4187 2743 4471 --fetch cache --layers --build \
  --surface PHerc0139/representations/predictions/surfaces/20250728140407-surface-20260413222639-surface-m7-L0-th0.2.zarr/0
```

Open `demo/review.tifxyz` in the corresponding volume. `layers.npy` contains 17 raw uint8 CT planes, `valid.npy` marks the usable positions, and `sampling.npz` contains the smoothed sampling locations and normals. A 384 × 384 array embeds the smaller disk. Values outside the mask are zero. On this example we reloaded 11,285 valid vertices, 11,048 complete cells and 44,192 sampled pixels per plane. A complete mask alone cannot verify sheet identity.

`--layers` recognizes the five acquisitions below. On other volumes provide `--raw` with the matching Vesuvius public masked raw CT key ending in `.zarr/0`. Use the 128-cube level-zero uint8 layout. The sign of the depth direction uses an approximate scroll center. Inspect the axis near folds and off-center scrolls.

## Protocol fixed before scoring ink

This is a follow-up to the [104-stroke geometry test](strokes-results.md) on known seeds and familiar surfaces. We know the masks, geometric outcomes and point counts. Here we fix a separate test of the **same frozen Reader V4** on the output of each tracer before running it on these disks. No model is fitted. The model or M7 may have seen related material. These are engineering measurements on public data. They cannot establish generalization to unpublished text.

Use all 104 previously defined seed locations on eight canvases. Keep every annotated XYZ on that canvas at Euclidean distance **24 through 112 voxels** from the non-ink seed, including both classes. Collapse identical XYZ within a canvas and drop exact contradictions. Across overlapping windows the same annotation can count more than once. We found 48,466 evaluations including 9,437 ink positives. Each window contains both classes. The positive-stroke selection deliberately locates tests near ink.

| Scroll | Acquisition | Windows | Evaluations | Ink |
|---|---|---:|---:|---:|
| PHerc. 500P2 | 20250820143440 | 19 | 11,248 | 3,180 |
| PHerc. 841 | 20250821151531 | 36 | 16,847 | 3,120 |
| PHerc. 814 | 20250804134230 | 5 | 1,871 | 292 |
| PHerc. 139 | 20250728140407 | 2 | 735 | 167 |
| PHerc. 1447 | 20250521151220 | 42 | 17,765 | 2,678 |

1. [Vesuvius Seed Surface](https://github.com/guge1930702070-ui/vesuvius-seed-surface/tree/e42b250c4f5fdf6091f4dd5e862580d78e997236) one-point mode and Disk get identical M7 input bytes, XYZ and initial tangent axes. Preserve each estimator's original mesh and mask. On a common grid of unit tangent-plane steps, keep positions with four valid corners, interpolate on triangles and apply the same local plane smoothing and normal estimation. Orient normals toward the outside of the volume in XY. Sample the matching native CT only then.
2. Use the same frozen Reader V4 input channels and normalization on valid pixels. Transfer scores by nearest unit tangent-plane position from the original seed frame. Labels do not choose a better-fitting surface, sign or offset. Several points can project onto one pixel.
3. **Primary outcome** is the mean over the 104 windows of non-interpolated average precision on the returned scores, multiplied by the fraction of all positives returned. A missed positive contributes zero. With no detected support this score is zero. Require a larger equal-window mean **and** strict wins in more than 52 windows for a positive overall result. Report each scroll and their equal-weight mean as well.
4. Also report standard AP and AUROC with missing predictions tied last, AP on common returned positions, and AP where both raw meshes intersect the annotation normal within four voxels (absolute incidence ≥0.60) and both have predictions. For a contact sensitivity test, use just positions where the reference normal passes through one M7 band of width ≤8 in ±10 voxels, reaching within two of the label. This last mask is a proxy for isolation, and cannot rule out echoes. For each diagnostic subset require at least ten positives and ten negatives per window. Report the number of eligible windows. All subsets are defined once for both methods.
5. The primary metric rewards coverage. The conditional measures can expose a tradeoff between that gain and ranking on the same returned points. Positions may correspond to different layers, so AP is not direct evidence of a readable manuscript.

## Reproduce

Use the [stroke test setup](strokes-plan.md#run), including the Vesuvius Seed Surface checkout, the compiled triangle test and PyArrow. Add the [pinned Reader V4 environment and weights](../stack/layer-plan.md#run) and keep the two checkouts on the Python path. Run from this repository. Use a fresh results directory, or resume a partial run only with identical inputs and code.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 \
  python3 -m recto.winding.disk_reader scores --cache cache --labels annotations \
    --weights reader-v4.pth --build
```

The scorer writes numerical measurements only. The public CT, M7 and labels use the [original licenses](../../DATA_SOURCES.md). Credit to the Vesuvius Challenge and contributors, Youssef Nader, Yohann Tschudi for HercuLabels, DomRusso2 for Reader V4 and the Vesuvius Seed Surface author. Derived measurements are CC BY-NC 4.0.
