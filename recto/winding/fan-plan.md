# Which reference surfaces can the exported grids reach?

[Projection and filtering](fan.py) · [Graph](fan.cpp) · [Scoring code](fan_test.py) · [Analytic checks](test_fan.py) · [Data credits](../../DATA_SOURCES.md)

[Generate the proposals](fan.md). This protocol fixes the external target comparison before scoring the candidates. We inspected raw data, phase and coverage of the reference meshes, tried several sampling geometries and checked output sizes and component areas. These are familiar data from earlier comparisons. The test is a common evaluation of exported geometry on one public crop.

## Region and controls

Use volume `20250521151220` of PHerc. 1447, voxel size 8.64 µm, XYZ lower corner (2208, 2560, 12752) inclusive, upper corner (3232, 3584, 14288) exclusive. The ZYX arrays have shape 1536 × 1024 × 1024. The contiguous uint8 SHA-256 digests are

- `337e04e12f90b73306c43115a37321cf5c2ec4dc7939dfa7ed2578a74684720b` for the public M7 field
- `bfa8cceb3a39dd7eeeb234bc3188aabfac287ee69c2c68819b6095c557545984` for the raw CT

**Scroll Layers.** Trace the public M7 field with a moving origin outside the crop. No mesh, raw CT, reference normal or ink score enters this reconstruction. Use the 80 largest connected grids by corner area. A comparison with all grids up to 1,600 by area is a size diagnostic.

**HoloLock.** Use the [0.5.1 verification settings](https://github.com/HassamGani/hololock/blob/d869f6392206efa13490831710f83812fcf1c75e/scripts/run_unwrap_v051_verification.py) with M7 and CT and its own export rule of 80 grids by valid vertex count. Recompute the crop axis using the [author's L4 radial gradient procedure](https://github.com/HassamGani/hololock/blob/d869f6392206efa13490831710f83812fcf1c75e/scripts/fetch_phase2_data.py). The original precomputed axis metadata is unavailable here. Treat our rerun separately from the [published measurements](https://github.com/HassamGani/hololock/blob/d869f6392206efa13490831710f83812fcf1c75e/benchmarks/unwrap_v051.json).

## External positions and decision rule

1. Use every eligible PHerc. 1447 ATLAS-15k patch in the acquisition at the [pinned revision](https://huggingface.co/datasets/Qualzz20/ATLAS-15k/tree/fabd0c5496d5584a5f4c5783ee60d471198e182f), using the `3DINK_PRIZE_ALLOWED` filter in [our existing loader](../stack/atlas_eval.py). Also evaluate the three public registered windings w058, w060 and w062 as a separate cohort. Keep each vertex at least eight native voxels inside the crop, with a complete incident reference quad and a usable normal from the masked frame estimate (σ 0.68 grid spacings). We count 668,363 positions across 16 ATLAS patches and 17,063 positions across the three registered meshes. Multiple references can cover the same region.
2. Cast the 16-voxel segment centered on each target along its normal. Intersect all complete exported quads as pairs of triangles. Require absolute incidence cosine ≥0.60, including both normal signs. A missing intersection is a failure. The union score counts a hit if any of the 80 meshes crosses within the tolerance. The single-grid score takes the best one of those 80 for an entire reference patch or winding, ranked separately at each tolerance. This allows partial surfaces and rewards a coherent trace covering more of the patch. It uses reference information to measure attainable coverage and cannot automatically select the right mesh.
3. **Primary outcome.** For each of the 16 ATLAS patches, divide the best single-grid count within two voxels by its number of eligible positions. Weight the patches equally. Call an advantage consistent only if the mean is higher and the method wins more than eight of the 16 patches. Report the other method's wins and all ties. Compare the raw exported geometry first, regardless of the secondary tests.
4. Report single-grid hits at four voxels, union hits at one, two, four and eight voxels, and the same measures for the registered cohort. Count potential duplicate intersections if the range of qualifying depths within four voxels exceeds 0.05 voxel. This can include real compressed layers. Give equal-reference and pooled scores.
5. For a secondary comparison run [the same CT refit](../stack/refit.md) separately on each export. Keep the original set of 80. Use the default direction if the median XY normal dot the radial vector to the moving origin is positive, and flip when negative. Score these separately. Keep the original result visible even if the secondary ranking reverses.

The earlier ATLAS comparisons used rays between two registered flanks. Here the references supply the evaluation locations and normals directly. A reference hit or a large connected area alone cannot establish winding identity, new surface or readable ink. More vertices, wider coverage and repeated nearby surfaces can all help a union score. Inspect the CT before accepting any proposed segment.

## Area

Compute area from every complete cell using both triangles. Also sum the norms of the cross products of the two edges meeting at the upper-left corner, which is the area convention in the HoloLock report. Count grids whose Z span reaches at least 72% of the crop height, the threshold called `full_height` in that code, and separately report the count reaching at least 99%. All area figures describe proposals within a crop. A full-height label does not guarantee a gap-free sheet.

## Run the test

See [build and export](fan.md#run-it). The scorer expects a directory with exactly 80 segment subdirectories. It verifies the public ATLAS files and downloads missing reference data, including about 1.5 GB of Parquet shards. Use a new result name for each run. Each JSON includes the score for each export on every reference.

```sh
python3 -m pip install pyarrow requests imagecodecs
c++ -O3 -std=c++17 -fPIC -shared -DMEASURE_OUTPUT_MESH recto/stack/atlas.cpp -o recto/stack/output_hits.so
python3 -m unittest recto.winding.test_fan
python3 -m recto.winding.fan_test proposals fan-raw.json --fetch cache --atlas atlas
```

For the secondary comparison, extract the raw crop once and reuse it for both methods. Substitute the corresponding HoloLock export directory and new report names for the other pair of runs.

```sh
python3 - <<'PY'
from pathlib import Path
import numpy as np
from recto.stack.input import Scan
from recto.stack.refit_test import volume
from recto.winding.fan import LOW, HIGH
v = Scan(1447, Path("cache"), online=True)
np.save("ct.npy", volume(v, LOW[::-1], HIGH[::-1]))
PY
python3 -m recto.winding.fan_test proposals fan-ct.json --fetch cache --atlas atlas --refit ct.npy
```

The HoloLock reproduction uses 448-slice slabs overlapping by 84 and 576-pixel tiles overlapping by 128, cell stride 6, mesh step 3, at least 25 surfels per sheet, 56 relaxation iterations, intrinsic flattening with 8 SLIM iterations and up to 1,600 grids. To fit the available CPU memory, we call the upstream first-stage feature extractor in 72-slice subvolumes with 24 slices of context on each side and whole-tile intensity levels. We store structure tensors only at the selected samples. On a 208 × 210 × 234 real crop the probability, smoothed CT, junction risk and all tested fields of 20,419 surfels were bit-identical to the direct implementation. The full rerun uses checkpoints between blocks and stages. The test only needs the exported surfaces.
