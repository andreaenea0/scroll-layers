# Independent CPU comparisons

These optional tools answer two questions about the [439-start experiment](../docs/benchmark.md).

* **What do the other tracers produce on the same scan and prompt?** [native.py](native.py) reruns Villa 0.50, CT refit and CT accept from [PR 3024](https://github.com/ScrollPrize/villa/pull/3024) and saves grids for the comparison panels. The main table uses the authors' published scores. CPU reruns can differ.
* **Do the saved Scroll Layers scores agree with another implementation?** [check_mesh.py](check_mesh.py) reads saved predictions and ATLAS references. It runs two unmodified scoring files from the publication with a [small interface to Villa geometry](seed_surface_stub.py). The original `seed_surface` dependency is missing from the release. This is a partial reconstruction of the scoring stack.

Neither comparison changes the tracer. All commands below run from the **root of the Scroll Layers checkout**. Use separate output directories for each experiment.

## Inputs from the main benchmark

If you already ran the evaluation with `bench.run`, reuse that cache and run directory throughout. The examples below use `cache` and `output/main`. For a new full evaluation, use the regular Scroll Layers environment from the [main README](../README.md).

```bash
python -m pip install -e '.[benchmark]'
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m bench.run predict --cache cache --run output/main --jobs 2 --fetch
python -m bench.run score --cache cache --run output/main --jobs 2 --fetch
```

These two commands permit large downloads. The full benchmark needs tens of gigabytes for CT and up to 8.67 GB for ATLAS Parquet files. Omit `--fetch` with a prepared cache. Check the [data terms](../DATA_SOURCES.md) before downloading or sharing derivatives.

| Input | Used for |
|---|---|
| `cache/starts.json` and `cache/scores1.json` | Frozen public prompts and published per-method scores |
| `cache/reference/<id>.npy` | Raw pitch-2 XYZ grids verified against the start manifest |
| `cache/volumes/<scroll>/<scan>.zarr/0/` | Native CT metadata and uncompressed 128³ uint8 blocks named `z.y.x` |
| `output/main/predictions/<id>.npz`, `experiment.json`, `candidate.json` | Saved Scroll Layers geometry, revision and comparison scores |

## Comparison environment

Use Linux x86-64, glibc 2.28 or newer, a C++20 compiler called `c++`, [uv](https://docs.astral.sh/uv/) and regular CPython 3.14 with the GIL. The fixed wheel list includes CPU PyTorch 2.12.1. Allow several GB of disk for the environment and at least 3 GB of RAM per inference process as a starting estimate. The comparison environment does not need the compiled Scroll Layers extension.

```bash
uv venv --python 3.14 .venv-comparisons
PY=.venv-comparisons/bin/python
"$PY" -B comparisons/snapshot.py --fetch-sources
uv pip install --python "$PY" --no-index --no-deps --only-binary=:all: \
    --require-hashes -r comparisons/requirements-linux-cpu.txt
"$PY" -B comparisons/snapshot.py --environment
"$PY" -B comparisons/test_native.py -v
"$PY" -B comparisons/synthetic.py
"$PY" -B comparisons/smoke.py --out output/cpu-smoke
```

The environment setup downloads Python and wheels as needed. `--fetch-sources` obtains the 55 listed Villa files and two scoring modules into `comparisons/.cache/`. [snapshot.py](snapshot.py) checks SHA-256 digests, Git blob IDs for Villa and the wheel list. Missing or altered files stop offline verification. Existing files are never replaced. The tests use artificial meshes, simulated HTTP responses and randomly initialized networks. The smoke test compiles a CPU sampling adapter and needs a fresh output directory.

## Check the scores without tracing

The comparison environment variable `PY` below refers to `.venv-comparisons/bin/python`. Model weights and CT blocks are unnecessary for this check.

```bash
"$PY" -B comparisons/check_mesh.py --cache cache --run output/main \
    --out output/cross-check
```

The script verifies the 439 IDs, reference hashes, prediction geometry hashes, seed points and primary limit of 17.5. It checks prediction identities against the experiment revision when available. `adapted.json` has the recomputed values. `comparison.json` identifies all per-field differences. `run.json` records versions, hashes and exact row matches.

In the [recorded check](../evidence/cross-check.json) all 11 values matched exactly on each of 439 starts. That result applies to those saved grids. The public runner uses the same geometry adapter and has updated paths and command-line options. The wrapper's own hash can therefore differ.

The release provides `front_seed.py` and `front_metric.py`, which import `seed_surface.render` and `seed_surface.retrace`. The stub maps face validity, corners, bilinear interpolation, unit vectors and spatial indexing to [Villa consensus.py](https://github.com/CanadaApollo6/villa/blob/d4f8ee852f85f1561df8d042e98b4c55fb60b316/vesuvius/src/vesuvius/neural_tracing/tracers/sheets/tracing/ct_accept/consensus.py). It accepts only the zero dummy normal field used in this metric, adapts the closest-face call and supplies an unused fourth return value. The published code computes the analytic normals and final scores. Agreement on this sample does not establish equivalence for degenerate faces, ties or points extremely close to a threshold.

## Rerun the tracers

The **model download is separate**. The first command permits about 307 MB of downloads. For an offline check use `--check-weights` in place of `--fetch-weights`.

```bash
"$PY" -B comparisons/snapshot.py --environment --fetch-weights
"$PY" -B comparisons/native.py --cache cache --plan --out output/native24 \
    --seconds 750 --jobs 1 --fetch-ct --max-new 1200
```

`--plan` reads [evidence/plan.json](../evidence/plan.json), taking the three named examples followed by the ordered sample of three starts from each of seven scrolls. To use an explicit ordered JSON array of distinct public IDs, replace `--plan` with `--ids path/to/ids.json`. To replay the full set in its own directory, run

```bash
"$PY" -B comparisons/native.py --cache cache --all --out output/native439 \
    --jobs 2 --seconds 750 --fetch-ct --max-new 1200
```

**Restart with the same command and output directory** after exit code 75. This indicates a pause for the time, request or disk budget. Each invocation gets a fresh budget. The time limit is checked between CT reads and starts. Individual operations can take longer. Completed records survive an interrupted run. The current unfinished start may be repeated. Scoring begins after every selected start has a complete grid. A successful run returns zero and writes `report/run.json`.

* Omit **both** `--fetch-ct` and `--max-new 1200` for offline use. The main benchmark caches selected blocks by prompt. The networks request regions along their evolving fronts, so additional blocks can be needed even with a complete main run. The local `.zarray` is always required.
* The example allows up to 1,200 public CT GET attempts per invocation across both workers, including retries, or at most 2,400 MiB of valid blocks. Each successful block is added atomically without replacing existing files. The cache filesystem must support hard links. The free-space reserve defaults to 8 GiB. HTTP 404 uses the verified Zarr zero fill. Other failed requests stop the run after any retries. Block digests check consistency across reads. There is no independent checksum manifest for the CT.
* Each process loads its own networks and uses one CPU thread. Villa uses threshold 0.50 and up to 12 steps. The other pipeline starts with Villa at 0.10, applies local tracing and normal refit, then uses acceptance threshold 0.92. The default refit grid comes from the intermediate mask returned by CT accept. Add `--time-refit` on a fresh run to measure it independently and verify identical masked coordinates.
* `report/scores.csv` and `report/scores.json` contain all three methods, including stopped starts. `aggregate.json` applies the equal-scroll benchmark to the selected IDs. With the verified `scores1.json` present, `delta_vs_published.csv` reports rerun minus published values. `timings.csv` includes elapsed times and time outside the CT reader. Initialization, compilation and network reads can affect timings. To time a warm cache, run again offline in a fresh output directory.

## Replay the 216 external starts

Use the main environment to [prepare the external cache](../docs/fiber.md#replay). That procedure writes `cache/external.json`, fetches the individual CT metadata and verifies the reference grids. If the external data are already cached, `python -m bench.extra --cache cache` is sufficient to recreate the manifest. Then use the same comparison environment and models as above.

```bash
"$PY" -B comparisons/native.py --cache cache --external --out output/native216 \
    --jobs 2 --seconds 750 --fetch-ct --max-new 1200
```

As with the full run, repeat after exit code 75. All 216 prompts must match the [fixed manifest digests](../bench/extra.py). The original publication has no scores for this set. To compare the three CPU reruns with the two recorded Scroll Layers outputs, return to the main environment.

```bash
python -m bench.cohort --native output/native216/report/scores.json
```

Override `--primary` and `--filtered` with your own candidate JSON files to compare fresh runs. An empty start counts as zero coverage. A dash in the reverse precision column indicates a scroll where no start returned central faces.

## Make the four-way panels

Return to the regular Scroll Layers environment with the benchmark extras installed. `--baseline` takes the **native run root** containing `records/<id>/grid.npz` and `records/<id>/info.json`. Both files must come from the same start. The grid contains the `villa_xyz`, `villa_ok`, `accepted_xyz` and `accepted_ok` arrays. The panel reader verifies the grid hash, prompt hash and native CT mode.

```bash
IDS="PHerc1447-x03375-y04625-z11478 PHerc1203-x02082-y02843-z07203"
IDS="$IDS PHerc0800-x04155-y05097-z11788 PHerc0125-x06227-y04355-z10721"
python -m bench.panel_data --cache cache --run output/main \
    --baseline output/native24 --ids $IDS --out output/panel-data
for id in $IDS; do
    python -m bench.panels "output/panel-data/$id.json" --cache cache \
        --out "output/panels/$id.png"
done
```

For extra CT blocks needed by display slices, add `--fetch` to `bench.panels`. This is a separate download option. The numeric panel shows scores on original coordinates before display rounding. The CT panels use the same acquisition and XY planes for all surfaces.

## Scope and licenses

The adapters here are [MIT licensed](../LICENSE). No external source files, CT, weights or reference meshes are bundled. See [data, attribution and reuse](../DATA_SOURCES.md) for the full credits.

* [Villa at the PR commit](https://github.com/CanadaApollo6/villa/tree/d4f8ee852f85f1561df8d042e98b4c55fb60b316) is MIT licensed, copyright 2024 Vesuvius Challenge. [villa-files.json](villa-files.json) pins the subset, including its license. Only the checkpoint loader changes, to enforce `weights_only=True`. The adapter rejects unsafe checkpoint globals. [backend.py](backend.py) compiles the upstream CPU sampler and normalization definitions, uses SciPy for 4-connected components and supplies a local level-0 reader. It omits the full vc_reader build and writes NumPy grids. CPU arithmetic, model precision and implementation differences can change the rerun.
* [CanadaApollo6's evaluation and five auxiliary models](https://huggingface.co/CanadaApollo6/sheet-tracer-ct-accept/tree/36262f70820155b196e5c2cd3468923011e34201) list [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). The [base checkpoint](https://huggingface.co/scrollprize/sheet_tracer_7pt_gap60/tree/443497f0f584f6b3e414b4379c6ad4ed1d7faacc) has separate terms. Its pinned repository does not declare a license. This project grants no rights to it.
* [ATLAS-15k](https://huggingface.co/datasets/Qualzz20/ATLAS-15k/tree/fabd0c5496d5584a5f4c5783ee60d471198e182f) lists MIT. Native images remain subject to the [Vesuvius Challenge data terms](https://scrollprize.org/data#licenses).
