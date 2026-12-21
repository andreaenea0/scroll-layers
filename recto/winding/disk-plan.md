# One point on five scrolls

[Estimator](disk.py) · [Line tracer](front.cpp) · [Comparison](disk_compare.py) · [Data sources and terms](../../DATA_SOURCES.md)

## Comparison fixed before evaluating the last 30 locations

The [Vesuvius Seed Surface study](https://github.com/guge1930702070-ui/vesuvius-seed-surface/tree/e42b250c4f5fdf6091f4dd5e862580d78e997236) publishes 44 locations and a CPU solver. We use its one-point mode, without the four optional handles. Both methods get the exact same public M7 bytes, the same seed, the same initial tangent axes and the same projected evaluation locations. All distances are in level-zero voxels. Neither method gets CT intensities or other mesh vertices for inference.

We used the 14 locations in `cases.json` for development. The manifests, reported peer results and inputs to all three groups are public. We cached those inputs first. This commit fixes the implementation and comparison before running our solver on the other 21 + 9 locations. Nearby windows can overlap and the reference meshes have errors. These are engineering comparisons on released data.

* Primary endpoint is the **equal-window mean fraction of reference points fully supported and within two voxels**. Compare the 30 additional sites together. Report 21 from PHerc. 139, 800 and 1447 and nine from 814 and 500P2 separately. A gain in both groups is required for a claim that the coverage gain transfers to both. Report wins, ties and losses.
* Use the original 19 × 19 neighborhood and projected 116-voxel disk. Exclude invalid vertices and positions within one voxel of the supplied seed. Score absolute depth error parallel to the shared seed normal with the original bilinear interpolation. Full support requires at least 1 − 10⁻⁹ interpolated mask weight. An unsupported point contributes zero successes. A rejected seed stays in the denominator.
* Also report full support, pooled one-, two- and four-voxel counts, supported errors over six, mean absolute error (MAE) on common support, and MAE over **all** estimates ignoring both masks. The last measure matches the peer's dense headline metric. A larger area can come at a cost in error rates. Report both. Subsample our two-voxel grid to four voxels as a spacing check.

## Method

A front moves through neighboring M7 profiles, carrying predicted slope over short gaps and penalizing the largest jump on each path. Separately, a smoothed 3D gradient tensor gives a local slope field. We integrate slopes by a discrete cosine transform with a Laplacian penalty, recenter at the seed, and re-evaluate six times. Two bounded corrections use the front only near the integrated estimate. The export mask keeps an edge-connected component of quads close to the seed. It can include carried samples and estimates between bands, even through a gap at the center. A supported estimate still needs visual review. Steep folds cannot be represented by a single depth.

Development gave 1,144/1,479 hits versus 945/1,479, 9 wins, one tie and four losses. Dense MAE was 1.371 versus 1.395. Supported errors over six were 16 versus 15. The first version followed a neighboring band at all 102 probes of one PHerc. 1447 case. This motivated the independently integrated seed constraint.

## Reproduce

Run from the root with a C++17 compiler and Python 3.12. The comparison uses the peer's MIT-licensed code from its own checkout. Credit to the Vesuvius Seed Surface contributors for the cases, reference lookup, initial structure-tensor frame convention and scoring protocol. The public Vesuvius Challenge M7 predictions and registered meshes retain [their own terms](../../DATA_SOURCES.md).

```sh
git clone https://github.com/guge1930702070-ui/vesuvius-seed-surface.git ../seed-surface
git -C ../seed-surface checkout e42b250c4f5fdf6091f4dd5e862580d78e997236
python3 -m pip install -r ../seed-surface/requirements.txt numcodecs
export PYTHONPATH="$PWD/../seed-surface:${PYTHONPATH:-}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2
python3 -m recto.winding.disk_compare cases cases.json --cache cache --build
python3 -m recto.winding.disk_compare holdout holdout.json --cache cache
python3 -m recto.winding.disk_compare external external.json --cache cache
```

The cache uses the public bucket layout. The output contains counts, errors and M7 cube digests. A missing input is an error. No public reference mesh or model weights are bundled.
