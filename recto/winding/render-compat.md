# Matching a published CT render from the native scan

Can a researcher reproduce a published surface volume without installing an older VC3D? [allanon2's report on PHerc. 139](https://github.com/ScrollPrize/villa/issues/3093) and [the earlier report on PHerc. 343](https://github.com/ScrollPrize/villa/issues/2049) motivated this test on a third scroll. The reference is the public stack from **PHerc. 211**. This question concerns repeatability. A render differing from the historical reference can still be useful, or even better, for reading.

## Method

[render_compat.py](render_compat.py) interpolates XYZ bilinearly at pixel centers, takes a unit normal from centered differences at the closest grid knot, then samples the native scan by trilinear interpolation and truncates to uint8. The 28 planes are centered on half steps. This implements the small subset of the historical renderer needed for a fully supported interior crop at scale 1. It rejects missing local CT chunks, invalid knots, non-square scales and unapplied masks. Online access follows the repository’s Zarr convention of filling absent chunks with zero. Use a verified local copy for the strict support check. It does not depend on either VC3D binary. The public CT, XYZ positions and sampling flags fully determine the output. The script emits a ZYX array and a JSON record of the input and output digests.

## Pilot and locked check

The pilot at (x, y) = (128, 1152), size 256 × 256, used Linux builds of VC3D. Compared with the published reference, the older default at `f7756c7` matched 99.6010% of individual samples, the default at `adbc99a` matched 15.7931%, and its explicit linear setting matched 31.4367%. The Python sampler matched 99.6383% of the reference and 99.6058% of the older default, with a largest absolute error of one against both. We used the pilot to select the convention.

Before testing the remaining crops, fix **19** more non-overlapping 256 × 256 crops at y = 1152, at x = 384, 640, 896, 1152, 1408, 1664, 1920, 2176, 2432, 2688, 2944, 3200, 3968, 4224, 4480, 4736, 4992, 5248 and 5504. These use the rest of the regular grid with complete local coverage in the CT cache after a conservative support check. Columns 3456 and 3712 did not meet that check. Total 34,865,152 samples. No masking within a crop. This tests a different portion of one strip of the same mesh.

- Compare each method with the released CT stack over all planes. Also compare the Python sampler directly with the old executable. Report exact fraction, mean absolute error and largest error. Keep per-plane and per-crop counts.
- Require the sampler to match at least 99% of reference samples on **every** crop and exceed the exact fraction of both current settings on every crop. Include all failures.
- Repeat on the same crops through [the public ink_9um seed 42 model](https://huggingface.co/scrollprize/ink_9um/tree/7109667e2607db1b90c37c8b09cb876ea7fe7bb1/hybrid_3d2d-seed42), step 75,000. Use planes [6, 23), unflipped in file order, 128-pixel tiles at stride 64, a tapered blend, float32 CPU inference and no spatial smoothing. Measure absolute change from the output on the reference stack, in units of 1/255 before quantization. Report mean and maximum change, and how often the sampler has lower mean change than each current setting. These are sensitivity measures. They do not measure ink accuracy.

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
