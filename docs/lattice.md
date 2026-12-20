# Fit a sheet from a grid of landmarks

With a sparse lattice you can leave about 240 voxels between clicks **along both axes**. The [curve solver](spans.md) usually needs one click every 60 voxels along a curve. Both require correspondence. Each row must follow the same side of one winding, in the same order, and the same column in adjacent rows must identify corresponding positions. When you cannot establish that relationship, keep the traces separate.

## A real example from 36 positions

Use the [installed checkout](../README.md#try-it-on-real-ct). The short script below reads a supplied file of landmarks on PHerc0800. It keeps six points per curve. The fit receives the resulting positions and native CT. This command makes no call to the withheld surface.

```bash
python - <<'PY'
from pathlib import Path
import json
from regions.lattice import sparse
doc = json.loads(Path("regions/first/guides.json").read_bytes())["0800-small"]
with Path("marks.json").open("x") as f:
    json.dump(sparse(doc), f)
PY
scroll-layers span --fit lattice --anchors marks.json --cache cache --fetch \
  --out sheet.tifxyz --review-points uncertain.json --review-percent 20
```

Open `sheet.tifxyz` in the same native scan. The accompanying VC3D point file marks regions for inspection. Use [draft and revise](edits.md) for movable markers and a history of corrections. Those commands apply a different CT observation check to the same candidate geometry.

## Supply your own landmarks

The following example uses six point collections with six corresponding positions each. Check the order with `points --list`. Here rows are 12 cells apart, as are consecutive clicks along each row. Each grid cell spans about 20 native voxels. `--volume-id` confirms the catalog ID, which should be changed to match your data.

```bash
scroll-layers points --file clicks.json --lattice --ids 1 2 3 4 5 6 \
  --rows 0 12 24 36 48 60 --volume-id 20250521135224 --out my-marks.json
scroll-layers draft --fit lattice --anchors my-marks.json --volume scan.zarr \
  --volume-id 20250521135224 --budget 16 --out pass0
```

You can also detach a lattice from a pitch-20 TIFXYZ. Every selected intersection must be present. `--stop` is exclusive.

```bash
scroll-layers guides --rim sheet.tifxyz --lattice --rows 0 12 24 36 48 60 \
  --start 0 --stop 61 --stride 12 --out measured.json
```

Each JSON file contains `rows`, `cols` and an XYZ array of shape (number of marked rows, number of marked columns, 3). The indices on each axis increase by 3 through 12 cells at each step. Each axis spans at least 6 and at most 192 cells. The output starts at the first marked row and column. The landmark chord check rejects some implausible spacings. It cannot verify sheet identity. When the source declares a coordinate frame, also supply the same `--volume-id` and retain the frame in the converted file. See [click ordering](points.md) and [frame conversion](vc3d.md).

## Inside the fit

1. A natural cubic interpolant through all known positions predicts a surface and a coordinate chart.
2. Trace the gaps in one direction using the row curves as constraints. Transpose the problem and trace it again using column curves. Each direction can correct positions the other direction had to interpolate.
3. Exchange the positions estimated at the two sets of boundaries. Solve both families again. Combine estimates according to distance from each boundary and record their disagreement.
4. Refine the result by short-range CT profile registration. Hold the original landmark coordinates fixed, quantize to TIFXYZ precision, check the assembled cells and their orientation, and retain components touching an original mark. Mask unsupported geometry even when it contains a landmark.

The exported mask is essential. On the first two studies the unrestricted trial coordinates contained 73 irregular cells. The exported lattices had zero under our cell test. Passing that test cannot rule out a wrong winding, a distant excursion or a nonlocal self-intersection.

## Measurements from the original lattice mask

Each row averages regions within a native acquisition, then gives each acquisition equal weight. The final two columns pool the actual counts. A reverse match requires distance at most four voxels and normal cosine at least 0.8. The forward test applies the same thresholds to the centers of the reference faces. These are geometric measurements on public meshes. Corresponding points have been extracted from the reference, so real marking errors and time are separate questions.

| Public group | Regions | Marks | Interpolation | CT fit | Reverse | Reference hits | Distant / proposed |
|---|---:|---:|---:|---:|---:|---:|---:|
| [First](../evidence/revised/lattice-first.json) | 5 | 298 | 37.49% | 69.77% | 72.93% | 22,074 / 32,688 | 2,699 / 30,998 |
| [Second](../evidence/revised/lattice-second.json) | 8 | 379 | 37.14% | 74.40% | 78.01% | 30,116 / 39,888 | 2,406 / 38,318 |
| [Third](../evidence/revised/lattice-third.json) | 7 | 330 | 39.50% | 47.26% | 80.16% | 10,857 / 34,704 | 546 / 13,626 |

The first 13 crops all improved relative to interpolation. They had been used during development. The third group shows the sensitivity to missing CT. Only two of its seven crops improved. Four came from PHerc0172, where much of the original output was masked. Across all seven, **pooling the reference faces reverses the comparison**. Interpolation covered 13,539 of 34,704 faces and the lattice covered 10,857. In the third group 191 of 330 supplied positions survived masking. The later [twelve-region comparison](regions.md) tests two further observation policies, including cases at much finer scan resolution where simple interpolation is competitive.

## Repeat the measurement

```bash
python -m pip install -e '.[benchmark,zarr,vc3d]'
for group in first second third
do
  python -m regions.lattice detach --out output/lattices --study "$group"
  python -m regions.lattice predict --out output/lattices --study "$group" --cache cache --fetch
  python -m regions.lattice score --out output/lattices --study "$group" --cache cache --fetch
done
```

Prediction can be split by case with `--cases`. Scoring requires the entire group and verifies the source mesh, supplied points, output masks, tile measurements and exported coordinates. Use a fresh directory for a different version. The first run may download several gigabytes of CT. Omitting `--fetch` requires all needed images in cache.
