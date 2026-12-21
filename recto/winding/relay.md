# Extending a four-mark trace across Scroll 1

Mark a short stretch of one layer in the CT. A single prediction over a wide area can jump across a neighboring layer far from the guide. **Relay** moves a short prediction window along the surface. Every 20 voxels the previous trace supplies a new local guide, with no extra clicks. The grid for the final TIFXYZ stays fixed.

[First 831 guides](relay-results.md) · [1,192 further guides](relay-check-results.md) · [Add a review point](relay-check.md) · [Window code](relay.py) · [Spatial v5 adapter](relay_spatial.py) · [Two tests](relay_test.py)

## Run

We built this adapter for [RadmehrVafadar](https://github.com/RadmehrVafadar)'s [Scroll Trace, Spatial v5](https://github.com/RadmehrVafadar/scroll-trace/tree/38d6f8e437cdcd8978516e0b15588d3759ad276e). It uses the original network and its features, scoring function, guide parser, scan loader and mesh writer. Obtain that separate dependency directly from its author, subject to its own terms. No upstream code or weights are bundled. Our MIT license applies to our additions.

From the Scroll Layers root in a fresh Python 3.12 environment:

```sh
git clone https://github.com/RadmehrVafadar/scroll-trace.git
git -C scroll-trace checkout 38d6f8e437cdcd8978516e0b15588d3759ad276e
python3 -m pip install -r scroll-trace/requirements-spatial.txt
export PYTHONPATH="$PWD/scroll-trace${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -m recto.winding.relay_spatial scan.zarr guide.json trace64
```

Use a native Z,Y,X uint8 scan or a 3D NumPy array. Use the same coordinates in the scan and the VC3D point collection. To select a collection from a point export add `--collection 0` for the first one. A compact ordered guide looks like this, with **illustrative coordinates only**:

```json
{"control_points":[{"xyz":[48,106,96]},{"xyz":[64,107,96]},{"xyz":[80,109,96]},{"xyz":[96,110,96]}]}
```

For a local crop specify its global first voxel in XYZ with `--origin X Y Z`. Choose a new output directory. Review the returned TIFXYZ against the CT before accepting any expansion, especially the first few rows after each new guide. Incorrect assignments can propagate.

## Two uses

- **Long reach** uses the original v5 at half-width 24. A new window of the same size is centered 20 voxels to each side, then 40. On each column its integer depth origin follows a smoothed copy of the predicted seam. [Local patch matching](relay.py) gives a new 13-sample CT profile track, combined with optical flow and centering. The inner part of the old trace stays fixed. Each forward half of the new window replaces the outgoing prediction, including four voxels of overlap. The result extends 64 voxels to each side. The predictor receives the same raw scan and original four marks as a single wide v5 call.
- **Short reach** uses `--half-width 24 --two-pass`. Read the window in both transverse directions. Average class probabilities. A tentative low-penalty estimate identifies ambiguous regions. Increase the cost of selecting another sheet where evidence competes at similar depths. Estimate each height locally around its peak and replace isolated discrepancies over three voxels with a neighborhood median twice, preserving the center row. A sharp real bend may be lost. Two passes require more work.

These are two distinct experiments. Applying the optional second pass recursively is possible but outside the primary comparisons.

## Evaluation fixed before running on the 13 regions

Follow [the external panel](https://github.com/RadmehrVafadar/scroll-trace/blob/38d6f8e437cdcd8978516e0b15588d3759ad276e/docs/surface-spatial.md). We saw the published baseline and verified the input hashes beforehand. We used the first three original development regions for design. They are in the upstream model's fitting set. We did no training. The confirmation set consists of 13 public regions, 831 guides in one Z band. It cannot establish transfer across scrolls.

1. **Primary long-reach test.** Compare Relay with a single Spatial v5 call at half-width **64**, using identical fixed rays and four original marks. Count all eligible predictions **26 through 64 voxels** from the central row in either direction. Eligibility requires the original instance ID somewhere on integer offsets −64 through +64 along that ray. Report the full half-width too. This is a new extension of v5's test.
2. **Original reach.** Compare two-pass and unchanged v5 at half-width **24**, each with the original 569,337 eligible rays. Reference checks are 541,283 target hits and 1,830 other-sheet contacts for v5's published setup.

Both comparisons require **more hits on the target and fewer hits on other IDs** than the same-run reference. Count every eligible ray, including missing output. An unlabelled voxel fails to establish either identity. A different nonzero ID is an error. Report per-region counts, number of traces with any such error and adjacent grid edges whose depth offsets differ by more than eight voxels. Jumps use the full predicted grid, including rays without a label. They are a warning, not a second manual assessment. The voxel counts are spatially correlated.

```sh
python3 -m recto.winding.relay_test local-cache
```

Use `--region 0` for the first region in upstream order. Pass `--offline` to require cached volume and mask NRRDs. The evaluator checks the pinned manifest, source and model digests. Both methods run under the same local numerical libraries. We used NumPy 2.3.5, SciPy 1.16.3, Torch 2.10.0+cpu and OpenCV 5.1.0 here. The upstream setup pins newer Torch and SciPy and an earlier OpenCV. The frozen v5 configuration has the optional compiled path search disabled. The local inference harness left the unused training split and disabled Numba path unavailable.

## Data

Data used in the preparation of this comparison were obtained from the **EduceLab-Scrolls** dataset. Parsons, S., Parker, C. S., Chapman, C., Hayashida, M., & Seales, W. B. (2023). *EduceLab-Scrolls: Verifiable Recovery of Text from Herculaneum Papyri using X-ray CT.* ArXiv [Cs.CV]. [doi:10.48550/arXiv.2304.02084](https://doi.org/10.48550/arXiv.2304.02084). Credit the Vesuvius Challenge for the Scroll 1 volumetric instance labels and the Scroll Trace author for the fixed regions and scoring protocol. Follow the [data terms](https://dl.ash2txt.org/LICENSE.txt) before fetching. All CT, masks and individual scan-derived paths stay local.
