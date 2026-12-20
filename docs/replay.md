# Reproduce the current rim-extension comparisons

Every command below runs in a checkout with the [main dependencies](../README.md#try-it-on-real-ct). The [initial study](benchmark.md) records the parameter choices and measurements before a stricter check for missing CT. This page describes the later rerun. Both use the same seven XYZ samples and seven forward vectors per start.

## Check the tables

The 439-site comparison checks the scores published by CanadaApollo6. The external comparison uses a fresh CPU run of the same upstream methods on 216 different prompts. The first command downloads two small upstream evaluation documents. These commands do not read CT or the ATLAS reference grids.

```bash
python -c 'from bench.sources import protocol; protocol("cache", fetch=True)'
mkdir -p output
python -m bench.aggregate --starts cache/starts.json --scores cache/scores1.json \
  --candidate evidence/revised/default-evaluation.json --name guarded-evaluation \
  --markdown output/replay.md --json output/replay.json
diff -u evidence/revised/default-summary.md output/replay.md
python -m bench.aggregate --starts cache/starts.json --scores cache/scores1.json \
  --candidate evidence/revised/fiber-evaluation.json --name guarded-fe \
  --markdown output/replay-fiber.md --json output/replay-fiber.json
diff -u evidence/revised/fiber-summary.md output/replay-fiber.md
python -m bench.cohort --blocks evidence/external-blocks.json \
  --primary evidence/revised/default-external.json --filtered evidence/revised/fiber-external.json \
  --native evidence/native216.json --json output/external-replay.json
```

The [439-site primary comparison](../evidence/revised/default-summary.md) and [439-site fiber comparison](../evidence/revised/fiber-summary.md) include all nine published methods. The [216-site table](../evidence/revised/external-summary.md) reports paired differences, shared starts and all 15 scrolls. A label of “guarded-fe” identifies the fiber filter in the 439-site table.

## Reconstruct the surfaces

Each predict command receives the prompt and a local native CT volume reader. It cannot consult a target through that interface. Each score command loads the withheld reference separately. The ATLAS files alone require approximately 8.61 GB of downloads. Reserve at least 55 GB for the first cohort. The second cohort, native replay and extra studies need additional space. Do a single prompt first to check installation and bandwidth.

```bash
python -m pip install -e '.[benchmark,zarr]'
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m bench.run predict --cache cache --run output/main --jobs 2 --fetch
python -m bench.run score --cache cache --run output/main --jobs 2 --fetch
python -m bench.fiber --cache cache --run output/main --out output/main-fiber
python -m bench.extra --cache cache --fetch --blocks output/external-blocks.json
python -m bench.run predict --cache cache --split external --run output/extra --jobs 2 --fetch
python -m bench.run score --cache cache --split external --run output/extra --jobs 2
python -m bench.fiber --cache cache --split external --run output/extra --out output/extra-fiber
```

For a quick partial run append `--only PHerc1447-x03375-y04625-z11478` to **both** main predict and score commands in a separate directory. Skip the other commands. For longer jobs use `--start` and `--stop` on prediction to slice the sorted IDs. Wait for the full split before scoring it. After a rebuild or numerical change, choose fresh directories. Each full experiment writes a candidate JSON. Substitute those files in the table commands. The [comparison adapter](../comparisons/README.md) supplies native CT accept and Villa grids, including their validity masks.

## What changed after the original study

The current code checks the eight contributing CT samples for trilinear interpolation, screens the cells between vertices at 25 positions, and rejects neighboring folds and disconnected proposals. It can discard real material when a scan contains clipped black voxels. A score threshold cannot reinstate those locations. The checks are local. They cannot rule out every gap, self-intersection or transition to another sheet.

The original 439 and 216 results were already known before these additional checks. Their reruns show the cost of the new checks at unchanged thresholds. They do not form new independent test sets. The fiber rule was explored on the 439 and evaluated on the other 216. The [proposal chooser](choice.md) was explored after both comparisons. Repeated starts from one physical region can share errors. Spatial intervals resample occupied 1,024-voxel cubes within each scroll, with the same draws for both methods. Those intervals quantify uncertainty in the recorded comparison, conditional on the scrolls and reference meshes.

| Cohort | Method | Any distant face | At least 9 distant faces | Worst individual start |
|---|---|---:|---:|---:|
| 439 | Default | 47 | 14 | 66 / 91 |
| 439 | Fiber check | 15 | 4 | 36 / 96 |
| 216 | Default | 33 | 9 | 30 / 54 |
| 216 | Fiber check | 9 | 1 | 16 / 32 |

The last column uses the start with the most distant faces. These are counts of central faces, with no contiguity requirement. In particular, PHerc0211-x02159-y03911-z07674 retains 16 distant faces out of 32 after the filter. Inspect even a high-confidence output. [Metrics and sampling](benchmark.md#protocol-and-interpretation) · [Data and attribution](../DATA_SOURCES.md)

## Follow-up

The [native two-proposal comparison](choice.md) uses both CPU outputs on these starts. We then fixed the decision rule for [174 spatially separated starts](separated.md) and ran the same comparison again. The new locations and all scores are reported separately.
