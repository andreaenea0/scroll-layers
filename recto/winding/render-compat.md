# Matching a published CT render from the native scan

Can a researcher reproduce a published surface volume without installing an older VC3D? [allanon2's report on PHerc. 139](https://github.com/ScrollPrize/villa/issues/3093) and [the earlier report on PHerc. 343](https://github.com/ScrollPrize/villa/issues/2049) motivated this test on a third scroll. The reference is the public stack from **PHerc. 211**. This question concerns repeatability. A render differing from the historical reference can still be useful, or even better, for reading.

## Method

[render_compat.py](render_compat.py) interpolates XYZ bilinearly at pixel centers, takes a unit normal from centered differences at the closest grid knot, then samples the native scan by trilinear interpolation and truncates to uint8. The 28 planes are centered on half steps. This implements the small subset of the historical renderer needed for a fully supported interior crop at scale 1. It rejects missing local CT chunks, invalid knots, non-square scales and unapplied masks. Online access follows the repository’s Zarr convention of filling absent chunks with zero. Use a verified local copy for the strict support check. It does not depend on either VC3D binary. The public CT, XYZ positions and sampling flags fully determine the output. The script emits a ZYX array and a JSON record of the input and output digests.

## Render a sheet for a Zarr reader

For a complete segment or a rectangular region, [render_surface.py](render_surface.py) streams tiles into an uncompressed, single-level OME-Zarr v0.4 group. Set the physical pitch in micrometers. The following example uses PHerc. 211.

```sh
python3 -m recto.winding.render_surface volume.ome.zarr segment.tifxyz check.zarr \
    --pitch 9.362 --crop 128 1152 256 256 --strict
python3 -m recto.winding.render_surface volume.ome.zarr segment.tifxyz page.zarr --pitch 9.362
```

Open `page.zarr/0` for the uint8 CT in (slice, row, column) order. Read `page.zarr/support` for its two-dimensional geometric validity, 1 for a complete profile and 0 for an absent one. A hole in the mesh or a missing normal neighbor leaves a zero profile with support 0. Exclude these profiles before measuring or inferring ink. With `--strict`, any such hole rejects the entire output. Missing local CT blocks always stop rendering. As in the crop command, use a verified local copy when strict CT completeness is needed.

This export assumes a square TIFXYZ sampling grid, unit steps, native coordinates and isotropic CT. An input segment with a separate mask must first have the mask applied to a copy of the XYZ arrays. The default canvas size is the number of grid knots divided by the TIFXYZ scale. Cropped exports retain their offset in the metadata. The historical accuracy check applies to interior pixels only. There is no attempt to extrapolate through the edges. This writes a new surface volume and requires free space of approximately depth × height × width bytes plus the support array and chunk padding. It does not modify the source scan.

We read the 19 checked Zarr outputs back with zarr-python 3.4.2 and obtained the same 34,865,152 sampler values as in the comparison. A [small synthetic test](test_render_surface.py) covers holes, odd crops, normal reversal, missing native input and refusal to overwrite an existing output. Run it with `python3 -m recto.winding.test_render_surface` after installing the `zarr` package.

## Pilot and locked check

The pilot at (x, y) = (128, 1152), size 256 × 256, used Linux builds of VC3D. Compared with the published reference, the older default at `f7756c7` matched 99.6010% of individual samples, the default at `adbc99a` matched 15.7931%, and its explicit linear setting matched 31.4367%. The Python sampler matched 99.6383% of the reference and 99.6058% of the older default, with a largest absolute error of one against both. We used the pilot to select the convention.

Before testing the remaining crops, fix **19** more non-overlapping 256 × 256 crops at y = 1152, at x = 384, 640, 896, 1152, 1408, 1664, 1920, 2176, 2432, 2688, 2944, 3200, 3968, 4224, 4480, 4736, 4992, 5248 and 5504. These use the rest of the regular grid with complete local coverage in the CT cache after a conservative support check. Columns 3456 and 3712 did not meet that check. Total 34,865,152 samples. No masking within a crop. This tests a different portion of one strip of the same mesh.

- Compare each method with the released CT stack over all planes. Also compare the Python sampler directly with the old executable. Report exact fraction, mean absolute error and largest error. Keep per-plane and per-crop counts.
- Require the sampler to match at least 99% of reference samples on **every** crop and exceed the exact fraction of both current settings on every crop. Include all failures.
- Repeat on the same crops through [the public ink_9um seed 42 model](https://huggingface.co/scrollprize/ink_9um/tree/7109667e2607db1b90c37c8b09cb876ea7fe7bb1/hybrid_3d2d-seed42), step 75,000. Use planes [6, 23), unflipped in file order, 128-pixel tiles at stride 64, a tapered blend, float32 CPU inference and no spatial smoothing. Measure absolute change from the output on the reference stack, in units of 1/255 before quantization. Report mean and maximum change, and how often the sampler has lower mean change than each current setting. These are sensitivity measures. They do not measure ink accuracy.

## Results on all 19 further crops

**99.64% exact CT agreement, with every discrepancy at most one unit.** The independent Python sampler passed the [locked test](https://github.com/andreaenea0/scroll-layers/blob/a4b74392eca665ea40a93681e877441c2f913d43/recto/winding/render-compat.md#pilot-and-locked-check) in all 19 further crops. These results exclude the pilot. [Counts per crop and plane](render-compat.json) · [replay script](render_check.py).

| Render vs published stack | Identical values | Worst crop | CT MAE | CT max | Ink MAE | Ink max |
|---|---:|---:|---:|---:|---:|---:|
| VC3D f7756c7 default | 99.6241% | 99.5680% | 0.00376 | 1 | 0.17065 | 3.054 |
| VC3D adbc99a default | 21.7034% | 18.5416% | 2.76270 | 213 | 6.22039 | 141.120 |
| VC3D adbc99a linear | 36.3913% | 32.5872% | 1.25640 | 218 | 2.89733 | 48.452 |
| Python sampler | **99.6405%** | **99.5704%** | **0.00359** | 1 | 0.17724 | 2.847 |

There are 34,865,152 CT samples, of which 34,739,816 matched with the Python sampler. Its lowest exact rate at any one depth pooled across the strip was 99.5724%. Against the **old executable itself**, the sampler matched 34,734,358 samples (99.6249%), with MAE 0.00375 and max 1. It is an approximation to that renderer. The reference mesh is highly regular, the crops are interior, and only a single resolution and slice count have been tested.

The same seed 42 model on the released CT stack is the reference for the last two columns, on 1,245,184 output pixels per method. The sampler gave smaller mean ink changes than each new-build setting on **19/19** crops and than the old executable on **10/19**. The old executable has the slightly lower pooled ink MAE. Small CT changes can move predictions by different amounts. We measured neither accuracy against ink labels nor readability for a person. We cannot recommend changing the training or inference convention for a model without testing its actual task.

### Reproduce the comparison

Use Python 3.12, NumPy, SciPy, tifffile, CPU PyTorch 2.9.1 and the two official x86-64 Linux AppImages extracted into separate directories. The two paths below are their AppRun scripts. The last argument must be a new output directory. Both executables consume the same native level-zero CT. The local surface reference must contain its uncompressed Zarr v2 header and the 28 × 128 × 128 chunks at `0/0/i/j` where i is 9 or 10 and j runs from 3 to 26 and 31 to 44 inclusive. The native source must contain all requested blocks. For the primary check use both builds with the same mesh (x, y, z TIFFs and meta.json).

```sh
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 -m recto.winding.render_check old/AppRun current/AppRun volume.ome.zarr segment.tifxyz \
    surface.zarr step-075000.pth results
```

Append `--pilot` to run only the first crop (reference columns 1 and 2). The script checks the checkpoint SHA-256, applies percentile clipping and median absolute deviation scaling within each 17 × 128 × 128 tile, and blends the nine predictions per crop with floored Hann weights. There is no test-time augmentation. The JSON arrays under `per_plane` give exact count, sum of absolute differences and maximum absolute difference in file order. The `vs_old` entry compares the Python sampler directly to the older app. Each row also records a SHA-256 of every compared stack. A second run reproduced all stack hashes, plane counts and ink changes. An extra whole-crop cross-check on the first run read additional surrounding CT blocks for 14 crops. We verified each block set independently and report the digest for the tiled script here. The selected stack bytes were identical.

| Version | AppImage SHA-256 | vc_render_tifxyz SHA-256 |
|---|---|---|
| f7756c7 | `17d9f2649c5f42b76c39e4e09ec87412002f505577e48400693c477b581e9c05` | `ec50f0989539b2cf94d4e71f370fd7d73a813077cdf31f9fb9cadc2fcbfdb073` |
| adbc99a | `0affee8fad38c43909d4415d52b3604808146f175cfec3778576767935af27ae` | `68200674797d7b2824479eb8796a24ef68ec80116c421987e727e745cedfa7b9` |

## Source and settings

Use [PHerc. 211, segment 20261028201525-crop1711-lines123-v9](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0211/segments/20261028201525-crop1711-lines123-v9/mesh/20261028201525-on-20250821151803-9.362um.tifxyz/meta.json), [mesh coordinates](loupe-211.md#how-to-measure), [native CT](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0211/volumes/20250821151803-9.362um-1.2m-113keV-masked.zarr/0/.zarray) and the [published surface stack](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0211/segments/20261028201525-crop1711-lines123-v9/surface-volumes/9.362um-1.2m-113keV-volume-20250821151803.zarr/0/.zarray). Pass the local native Zarr or its Vesuvius HTTPS group URL with `--cache cache --fetch`.

```sh
python3 -m recto.winding.render_compat volume.ome.zarr segment.tifxyz pilot.npy --crop 128 1152 256 256
# Comparison on the same data, once per build. Also run adbc99a with --surface-interpolation linear.
vc_render_tifxyz --volume volume.ome.zarr --segmentation segment.tifxyz --scale 1 -g 0 \
  --num-slices 28 --slice-step 1 --flip-normals --cache-gb 1 --tif-output out \
  --crop-x 128 --crop-y 1152 --crop-width 256 --crop-height 256
```

Credit Angelotti et al., *Vesuvius Challenge – CT Scans of Herculaneum Papyri*, the Vesuvius Challenge tracers, VC3D contributors, scrollprize/ink_9um and the authors of the two issue reports. Public scan and derived measurements [CC BY-NC 4.0](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/LICENSE.txt). Source code MIT. No data or model weights bundled.
