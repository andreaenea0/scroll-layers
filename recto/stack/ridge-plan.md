# Does finer CT sampling improve the inside of a triangle?

[Ink ranking test](layer-plan.md) · [Reconstruction](ridge.py) · [Evaluation](ridge_eval.py) · [Flank selection](../winding/solver.py) · [Earlier ATLAS comparison](atlas.md) · [Data and licenses](../../DATA_SOURCES.md)

A winding traced at a pitch of about 20 voxels can pass close to a reference at its vertices and still miss the material between them. The new command starts with the existing two-flank M7 proposal and samples **raw CT in the interior**. It returns a separate three-times-finer surface in the same frame.

## Try it on PHerc. 1447

Use Python 3.10+ and a new output directory. The CT and M7 blocks for a whole winding can take several GB. The solver needs no compiler, training or GPU.

```sh
python3 -m pip install -r recto/flow/requirements.txt
export OPENBLAS_NUM_THREADS=1
python3 -m recto.stack.ridge 1447 58 60 review-ridge --controls --fetch cache
```

Open `review-ridge/ridge.tifxyz` as a new segment in scan `20250521151220`. Compare it with `original.tifxyz` and `coarse.tifxyz`. The two controls show the input prediction before correction and the correction sampled at the original grid spacing. These proposals overlap. Preserve both input meshes. A correct-looking transition into a crushed region can still change sheets.

Use `--offline cache` after populating the cache. To use complete local stores add `--ct volume.zarr --m7 prediction.zarr`. Missing chunks in those two stores are treated as zeros. For the other development cases replace the arguments before the output folder with `1447 60 62`, `139 45 47` or `139 49 51`. Add `--regional` for the last case.

## The method

1. Use the existing [peak gate](../winding/solver.py) and review mesh. Split each complete quad on its main diagonal and divide each triangle into nine. Interpolate positions and normalize the interpolated bracket direction.
2. Sample the native CT at every integer offset from −11 to +11 along that direction. Use trilinear interpolation, store the intensities in half precision and compute in single precision. Smooth with Gaussian sigma 0.95 voxels in depth and 1.02 fine-grid steps in each surface direction. Normalize the spatial filter by its valid support.
3. At half-voxel intervals from −6 to +6, evaluate `0.65 I(x+0.60) + 0.35 I(x+1.30) − 0.65 I(x−4.25) − 2 x²`. This favors a dense band with lower attenuation on the inward side. Interpolate the maximum with a local parabola. The displacement is bounded by six native voxels.
4. Remove vertices incident on [distorted or reversed cells](../winding/solver.py) relative to the subdivided input, then discard orphan vertices and very small components. Do not inpaint holes after this step. This is a local check. It cannot certify winding identity or rule out distant self-intersections.

## What was already known

The four development cases are the two gaps on each scroll above. We knew the earlier ATLAS scores, inspected intensity profiles around reference crossings, selected parameters and tested the new sub-grid positions there. The matched local-plus-CT control is a further development comparison. The following test concerns **other intervals**. It uses familiar public data. We have worked with the numbered meshes, CT and ATLAS before, including on different tasks. This is a prospective comparison of frozen code on an additional set of interval and patch combinations.

## Fixed PHerc. 139 test

Use all remaining two-step intervals with a positive global decision in the [earlier survey](../winding/regional.json). For middle index `i` use only meshes `i−1`, `i+1`, M7 and CT during reconstruction. There are 30 indices.

```text
24 25 26 27 28 29 30 31 32 33 34 35 36 37 38 39 40
43 44 47 48 49 51 52 53 54 55 56 57 58
```

**Primary comparison.** Score all off-grid rays with an eligible ATLAS-15k crossing. Compare `ridge` to both the uncorrected `review` and the unsmoothed two-flank `local` peak estimate. For a clear gain require higher within-two coverage both pooled and averaged equally by interval, with wins on at least two thirds of the nonempty intervals against each. Record every empty interval. Count ties separately. A failed reconstruction cannot earn hits. An incomplete evaluation leaves the test unresolved.

**Additional comparisons.** Score the midpoint, the coarse correction and `local_ridge`, which gives the same CT operation to a geometrically pruned local peak seed. Report the latter separately to identify which part of the method helps. Measure one- and four-voxel coverage, finite crossings and median absolute depth error among those crossings. Check each result against the numbered middle mesh by measuring vertex-to-triangle recall at two and four voxels. This is a different target with [documented discrepancies](https://github.com/ScrollPrize/villa/issues/3076). Report any reversals. Neither reference establishes physical sheet identity.

### How the test positions are fixed

- Start from the [existing active bracket rays](input.py). On each complete active quad, interpolate their start and end points separately by linear subdivision along the main diagonal. Use the line between the two interpolated points with length strictly between 4 and 80 native voxels. Exclude original grid vertices. This selection uses neither a candidate mesh nor the CT.
- Use all allowed patches of the [pinned ATLAS-15k release](https://huggingface.co/datasets/Qualzz20/ATLAS-15k/tree/fabd0c5496d5584a5f4c5783ee60d471198e182f) in this scan. Remove any patch with **any triangle crossing** on the coarse or subdivided grid of either PHerc. 139 development gap before testing new intervals.
- Apply the [same crossing test](atlas_eval.py) as before. Require six voxels of clearance from each ray endpoint and absolute normal cosine at least 0.60. Reject rays with a spread in qualified depths above three voxels. Use the midrange on the rest. Intersect the actual triangles of each output with those same rays. Missing intersections count as misses at every tolerance. Neighboring rays and overlapping intervals are correlated.
- A public patch can share upstream information with M7. Scores concern geometric agreement within the tested footprint. They cannot establish that the surface is newly recovered, give a reading, or quantify annotator time saved.

## Reproduce the comparisons

Use the repository root on Linux with C++17. Allow several GB of RAM, a substantial CT cache and time to stream the reference shards. The pure reconstruction above has no ATLAS dependency. The evaluation can run one interval at a time with `--middle 24` and a new output directory per invocation.

```sh
python3 -m pip install pyarrow requests
c++ -O3 -std=c++17 -fPIC -shared recto/stack/atlas.cpp -o recto/stack/atlas.so
c++ -O3 -std=c++17 -fPIC -shared recto/winding/crossing.cpp -o recto/winding/crossing.so
c++ -O3 -std=c++17 -fPIC -shared recto/winding/distance.cpp -o recto/winding/distance.so
python3 -m recto.stack.ridge_eval 139 report-139 --atlas atlas --fetch cache
python3 -m recto.stack.ridge_eval 139 dev-139 --atlas atlas --middle 46 50 --fetch cache
python3 -m recto.stack.ridge_eval 1447 dev-1447 --atlas atlas --fetch cache
```
