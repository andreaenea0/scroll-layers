# Checking the CT texture of a continuation

The default tracer emphasizes coverage. When a false continuation would be expensive, `--fiber-check` can reject more of the patch. It adds a texture consistency test to the default 17.5 mask. The separate `--limit` option changes the geometric threshold alone. The CLI keeps those two choices mutually exclusive.

```python
from scroll_layers.trace import trace
from scroll_layers.fiber import filter_fibers

# Use precisely the same image and origin in both calls.
original = trace(image, seed, advance, origin=origin)
cautious = filter_fibers(image, original, origin=origin)
```

## What the filter checks

Each complete quad supplies the centers of a 5 × 3 subdivision in local coordinates. At each center the [implementation](../scroll_layers/fiber.py) takes a stack of 33 normal offsets. At each offset it measures intensity and the anisotropy of first and second differences at two radii along the local horizontal and vertical axes. It combines narrow-minus-broad peaks in this directional contrast and in brightness. Missing faces have zero weight.

The face evidence is averaged at nearby vertices, with Gaussian widths of 1.7 rows and 4.8 columns. Clipping bounds the possible correction to the original disagreement. A vertex needs a risk score at most 9, subject to the original mask and connectivity to the rim. The surviving coordinates are bit-identical to their original values. The mask can abstain even if the default produced geometry. Acquisition orientation matters. The horizontal fiber prior may be inappropriate for a reoriented scan or the reverse side of a sheet.

## Evidence and limits

During exploration we compared multiple texture definitions, smoothing scales, cutoffs and weights on the six development and seven public evaluation scrolls. On those 439 public starts the selected filter reached 49.86% coverage versus 42.11% for CT accept, 96.26% versus 94.96% reverse precision and 0.264% versus 0.590% distant faces. Coverage was higher in each of the seven scrolls. Both methods returned faces on 314 common starts, with 97.21% versus 96.29% reverse precision. These comparisons are **exploratory**. The [filter plan](../evidence/fiber-plan.json) and [primary plan](../evidence/plan.json) record the distinction. The unfiltered measurements and CT windows stay fixed.

A separate study uses the first 16 eligible starts among 48 hash-ranked candidates on each remaining ATLAS scroll, or all eligible starts if fewer. The [selection code](../bench/development.py) uses reference geometry to obtain the initial prompt. The solver receives only the detached input and CT. This selection favors patches with continuous reference geometry. The 216 default predictions and scores had already been computed when the filter was developed. We kept their aggregate and per-start outcomes unexamined until fixing the filter. Two of these scrolls also occur in the separate TIFXYZ study. The PHerc0211 guide-line experiments concern another task.

The [216-start report](../evidence/external-report.md) uses the [same scoring definitions](benchmark.md) as the primary experiment. The decline in distant faces reflects both narrower geometry and complete stops. The comparison at 156 common starts isolates the change at sites that still produce a result. An offset on the wrong side of a thin sheet can pass the four-voxel check. This study measures geometry.

## Replay

From the checkout, after the [primary run](benchmark.md), use a **new output directory** for each filter pass.

```bash
python -m bench.fiber --cache cache --run output/main --out output/main-fiber
python -m bench.aggregate --starts cache/starts.json --scores cache/scores1.json \
  --candidate output/main-fiber/candidate.json --name fiber-check
```

To reproduce the separate study, allow additional storage and bandwidth for native CT. The first two commands can fetch source files. The others reuse the prepared cache.

```bash
python -m bench.extra --cache cache --fetch --blocks output/external-blocks.json
python -m bench.run predict --cache cache --split external --run output/extra --fetch --jobs 2
python -m bench.run score --cache cache --split external --run output/extra --jobs 2
python -m bench.fiber --cache cache --split external --run output/extra --out output/extra-fiber
python -m bench.cohort --blocks output/external-blocks.json \
    --primary output/extra/candidate.json --filtered output/extra-fiber/candidate.json
```

For the table alone use `python -m bench.cohort`. The repository includes the paired block IDs, scores, experiment digests and [attribution](../DATA_SOURCES.md). The optional [native comparison adapter](../comparisons/README.md) can also process the external manifest.
