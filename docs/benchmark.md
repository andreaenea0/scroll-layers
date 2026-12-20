# Initial seven-point study

These results predate the stricter checks for missing CT. For the implementation installed by default see the [current rerun](replay.md), the [two-proposal comparison](choice.md) and the [spatial follow-up](separated.md). The initial study remains available to reproduce older figures and quantify how the screens changed.

## Check the tables first

Use the [installation](../README.md#try-it-on-real-ct) and run from the project root. For a table-only replay there is no need to download any CT or ATLAS shard. The following code fetches the two pinned evaluation documents and checks their digests.

```bash
python -c 'from bench.sources import protocol; protocol("cache", fetch=True)'
mkdir -p output
python -m bench.aggregate --starts cache/starts.json --scores cache/scores1.json \
  --candidate evidence/candidate.json --name scroll-layers \
  --markdown output/replay.md --json output/replay.json
diff -u evidence/report.md output/replay.md
```

Substitute `evidence/limit-14.json` and `--name scroll-layers-14` for the tighter mask, or use 12 in both places. The full [machine-readable report](../evidence/report.json) includes the data hashes, per-scroll scores, matched-active precision and paired comparisons. Re-aggregation verifies 1,661 values in the published tables, to tolerance 2 × 10⁻¹². It does not rerun inference.

## Rebuild the original numerical implementation

The commands below use the original versions of the three changed tracer files. [The preparation script](../bench/historical.py) verifies the experiment manifest and all 12 historical numerical sources. It creates a separate directory for this experiment and leaves the installed tracer alone. Work from the repository root in an activated virtual environment. For this section stay in the new directory, where `cache` and `output` are relative to that directory.

Reserve at least 55 GB for an evaluation cache and intermediate results. Reference access alone can download 18 Parquet shards (about 8.61 GB). The CT reader fetches local neighborhoods on demand. Optional comparisons need additional space. Omit `--fetch` to limit a run to cached files.

```bash
python -m pip install -e '.[benchmark,zarr]' 'pybind11>=3,<4' 'setuptools>=77.0.3'
python -m bench.historical --out output/study-v1
cd output/study-v1
python setup.py build_ext --inplace
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m bench.run predict --cache cache --run output/main --jobs 2 --fetch
python -m bench.run score --cache cache --run output/main --jobs 2 --fetch
python -m bench.aggregate --starts cache/starts.json --scores cache/scores1.json \
  --candidate output/main/candidate.json --name scroll-layers \
  --json output/main/report.json --markdown output/main/report.md
python -m bench.limited --cache cache --run output/main --limits 12 14
```

The costly phase is restartable. Use `--start 0 --stop 20` for an initial slice of sorted IDs in `predict`. Use `--only PHerc1447-x03375-y04625-z11478` on both prediction and scoring to test a single site. Single-site scores are kept separate. An aggregate requires the whole split. If you rebuild the extension, change the numerical source or change the split, use another output directory.

The benchmark separates prediction from evaluation. The prediction worker receives a detached seed, advance vectors and acquisition URL. It has no reference grid input. Scoring checks the published digest of each raw grid and reconstructs its prompt. The source and experiment digests are in [experiment.json](../evidence/experiment.json). The [measurement table](../evidence/measurements.json) gives numerical output and CT digests per ID and elapsed times. Floating-point details and native binary hashes can change with compiler, hardware and package versions. The primary run used CPython 3.12.10, NumPy 2.4.6 and SciPy 1.17.1 on x86-64. The 10th, 50th and 90th percentiles of CPU time for the solver alone were 1.00, 1.75 and 2.05 seconds per start.

### How to render a check

After scoring, one can compare the candidate and reference directly on native CT.

```bash
id=PHerc1447-x03375-y04625-z11478
python -m bench.panel_data --cache cache --run output/main \
    --ids "$id" --out output/geometry
python -m bench.panels "output/geometry/$id.json" \
    --cache cache --fetch --memory --out output/example.png
```

`bench.panel_data` also accepts `--baseline` pointing to a native replay directory with a `records` subdirectory. This adds Villa at 0.50 and CT accept to the same panels. The display samples the ATLAS mesh by arc length, rounds display coordinates to 0.001 voxel and clips unused cells. Numerical scores use the full mesh and coordinates before rounding. Textures use a single sampling depth, bilinear grid interpolation and trilinear native CT sampling. For the XY overlays, each displayed valid quad is split into two triangles. Two planes are fixed by points [4,12] and [8,24] of the reference display grid. Hatching and empty overlays indicate absent coverage. An XY pair illustrates local behavior and cannot certify a whole patch.

### Independent CPU rerun

Return to the repository root for this section with `cd ../..` if you are in `output/study-v1`.

The [optional adapter](../comparisons/README.md) has its own environment, source pins and model downloads. It also reproduces the second scoring implementation below. To verify the [24-site comparison](../evidence/native24.md) from the rerun table without installing the adapter, run

```bash
python -m bench.replay --cache cache --scores evidence/native24.json
```

Substitute `output/native24/report/scores.json` for your own replay. The same command accepts a complete set of 439 reruns. This analysis deliberately keeps differences between reruns and published numbers visible.

## Protocol and interpretation

- **Choice of parameters.** The default was selected on 180 development prompts across PHerc0139, PHerc0175A, PHerc0306B, PHerc0814, PHerc0846A and PHerc0846B. Recover this split with `--split development` on both commands and a new `--run`. The primary [local plan](../evidence/plan.json) records the source digest and selection before the 439 candidate predictions were generated. This is a local record, without an external preregistration timestamp. The seven evaluation scrolls were kept separate for parameter selection. The benchmark and competing scores were public and we had prior experience on other regions of some scrolls.
- **Forward coverage.** The [metric](../bench/metric.py) samples 36 × 16 = 576 central queries per start at eight-voxel intervals. Their arc locations span 40–320 across and 80–200 along growth. For a hit the nearest point on a predicted bilinear quad must be within four native voxels and the oriented normal cosine at least 0.8. A missing prediction scores zero.
- **Reverse precision.** Test centers of predicted faces in the same nominal band against the reference with the same two conditions. A start is active if it has central faces. Average matched fractions over active starts in each scroll, then over scrolls. Abstentions reduce coverage and change which starts enter precision. Check the counts and the intersection of active starts when comparing methods.
- **Distant faces.** Pool all central predicted faces across starts. Count those at least eight voxels from the grid. A failure by orientation or between four and eight voxels need not be distant. For example, 42,519 of 45,400 central predicted faces matched at the default, with 527 distant. Zero of the 116,647 full-patch quads were flagged as folded. A sheet switch can escape either check.
- **Uncertainty.** The [aggregator](../bench/aggregate.py) gives equal weight to starts within each scroll and then to scrolls for coverage. It computes paired bootstrap percentiles with 10,000 resamples within scrolls, seed 151215. One analysis draws starts. The other draws 266 occupied 1,024-voxel cubes, keeping starts together within each block. Intervals describe these seven scrolls and do not account for every spatial dependency or generalization to other scrolls.
- **Primary result.** The default covers more of the reference than CT accept on 302 starts, less on 108 and the same amount on 29. The gain by scroll ranges from +8.47 to +21.65 percentage points. At 338 jointly active starts, reverse precision is 92.25% versus 95.10%. The [full report](../evidence/report.md) includes the more permissive Villa thresholds as well.
- **Sensitivity.** The 12 and 14 limits were checked after inspecting the default results. [Tightening](../bench/limited.py) the vertex mask retains only complete faces attached to the rim and re-scores the result. At 14 the coverage advantage over CT accept is +4.35 points (paired spatial interval +1.56 to +7.23), with a loss on one scroll. Treat these comparisons as exploratory.
- **Second scoring implementation.** We reread the saved grids through the published `front_metric.py` and `front_seed.py` with Villa geometry functions substituted for the missing `seed_surface` dependency. [All 11 recorded fields agreed at all 439 starts](../evidence/cross-check.json). Ties and degenerate faces may behave differently. This check is distinct from a replay in the author's original environment.

The public scores compare agreement with existing meshes. Partial reference coverage, annotation errors, close opposing faces and adjacent sheets all complicate physical interpretation. This benchmark alone cannot establish that the correct sheet was followed between samples. Evaluate a new acquisition on actual CT and keep a separate record of rejected regions.

[Upstream sources and licenses](../DATA_SOURCES.md)
