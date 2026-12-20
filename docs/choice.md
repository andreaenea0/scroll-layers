# Choose between two independent extensions

If you already run CT accept, you can use the fiber-checked CT tracer as a second proposal. This command picks one complete input and writes its geometry and validity mask to a **new TIFXYZ**. It does not merge faces, replace the source, or transfer other channels and annotations.

For an inspection point and a second outcome after a negative review, see [check-edge](spot.md).

## Run

Ask both tracers to extend the same seven XYZ clicks in the same direction, in the same native acquisition. Use the same row order, with up to 13 rows, 37 columns, pitch 10 across and pitch 20 forward. Check scan identity and direction yourself when they are absent from metadata. The CLI rejects conflicting recorded acquisition URLs and unequal seven-point starters. A match at the rim alone does not establish that the outputs follow the same winding.

```bash
scroll-layers trace --prompt example.json --cache cache --fetch --fiber-check \
  --out cautious.tifxyz
scroll-layers choose --first ct-accept.tifxyz --extra cautious.tifxyz \
  --out proposed.tifxyz
```

If you are using the [native comparison adapter](../comparisons/README.md), replace `--first ct-accept.tifxyz` with `--native-grid RUN/records/START_ID/grid.npz`. Only the two accepted geometry arrays are used. As with other data inputs, open files from trusted sources. If one tracer produced no file, inspect the other proposal directly.

The default policy, `longer`, selects the proposal with more complete central quads. It looks at 168 positions 80–200 voxels ahead and 40–320 voxels across. It uses no reference or ground truth. With `--policy rescue`, the first proposal is kept whenever it contains any central faces. The first wins ties under both rules. Exit code 3 indicates the chosen patch has no complete quad. The decision appears in the console and under `choice` in the output metadata. Inspect the result in XY before relying on it. A more complete proposal can lie on the wrong sheet.

## Evidence

We explored both policies after seeing the individual benchmark runs. The following comparison keeps the two input proposals unchanged and chooses between them using their own face counts. The extra proposal is the current fiber-checked Scroll Layers output.

| Cohort | Method | Coverage | Reverse precision | Starts with central faces | Distant faces |
|---|---|---:|---:|---:|---:|
| 439 starts, 7 scrolls | Published CT accept | 42.11% | 94.96% | 366 | 174 / 29,495 |
| | Rescue | 44.36% | 94.38% | 399 | 227 / 31,114 |
| | Longer | 56.79% | 94.83% | 399 | 217 / 41,733 |
| 216 starts, 15 other scrolls | CT accept CPU rerun | 41.54% | 96.42% | 172 | 25 / 13,216 |
| | Rescue | 43.88% | 96.56% | 187 | 28 / 14,136 |
| | Longer | 54.33% | 95.97% | 187 | 49 / 18,449 |

Longer changed 243 of 439 decisions and 97 of 216. Coverage increased on all 22 scrolls. Its gain over the first proposal was 14.68 percentage points on the seven (paired spatial 95% interval +12.71 to +16.80) and 12.79 points on the 15 (+9.68 to +15.41). On starts for which CT accept already supplied central faces, reverse precision changed from 94.96% to 95.46% for the 439 cohort and from 96.42% to 95.77% for the 216 cohort. Both policies increase the total number of distant faces. A user who cannot inspect a second proposal may prefer to keep the first one.

## Direct native replay on all 655 starts

For an additional check we ran the [CPU adapter](../comparisons/README.md) on the seven-scroll cohort too. Our CPU implementation of the comparison differs from the original publication. We therefore retain the authors' reported values above, and report these separately. We checked the shared seven-point inputs and recomputed the counts from **both** saved geometries at all 439 sites and at all 216 additional sites (1,310 grids).

| Input to the chooser | Method | Coverage | Reverse precision | Nonempty starts | Distant faces |
|---|---|---:|---:|---:|---:|
| 439 starts, native rerun | CT accept | 42.68% | 93.76% | 367 | 188 / 29,963 |
| | Rescue | 45.24% | 93.56% | 399 | 232 / 31,767 |
| | **Longer** | **57.16%** | **94.16%** | **399** | 229 / 42,001 |
| 216 starts, native rerun | CT accept | 41.54% | 96.42% | 172 | 25 / 13,216 |
| | Rescue | 43.88% | 96.56% | 187 | 28 / 14,136 |
| | **Longer** | **54.33%** | **95.97%** | **187** | 49 / 18,449 |

The longer policy changed 233 of the 439 native decisions and gained 14.48 percentage points of coverage (paired spatial 95% interval +12.49 to +16.62, smallest scroll gain +10.91). On the 367 initially usable starts reverse precision rose from 93.76% to 94.44%. The seven-scroll gain was positive on every scroll, as was the 15-scroll gain in the second cohort. The second cohort is the same experiment in both tables. More faces can mean more distant faces in absolute terms.

For CT accept, coverage matched the published value exactly at 105 of 439 starts. The mean absolute coverage difference was 1.875 percentage points, with an 81.076 point maximum on an individual start. Inspect the [direct comparison](../evidence/cpu439.md) for all three native alternatives and the [implementation notes](../comparisons/README.md) before treating a rerun as interchangeable with the published results.

[439 published control](../evidence/revised/combined439.json) · [439 native control](../evidence/revised/combined-native439.json) · [216 native control](../evidence/revised/combined216.json) · [Source licenses](../DATA_SOURCES.md)

```bash
python -m bench.complement --cache cache --fiber evidence/revised/fiber-evaluation.json \
  --json output/combined439.json
python -m bench.complement --cache cache --native evidence/revised/native439.json \
  --fiber evidence/revised/fiber-evaluation.json --json output/combined-native439.json
python -m bench.complement --external evidence/external-blocks.json \
  --native evidence/native216.json --fiber evidence/revised/fiber-external.json \
  --json output/combined216.json
```

The first two commands require the two upstream evaluation files in the [replay instructions](replay.md). To repeat the grid check on either native experiment, append `--native-grids PATH_TO_NATIVE_RUN --fiber-grids PATH_TO_FIBER_RUN` after both models have finished. The report's `verified_grids` field records whether this step ran. Table-only comparisons reproduce decisions and metrics with that flag set to false.

## Screen out a narrow start

```bash
scroll-layers choose --native-grid RUN/records/START_ID/grid.npz --extra cautious.tifxyz \
  --min-width 6 --out checked.tifxyz
```

A proposal can reach a long way after passing through a narrow strip at the start. The optional width check requires a contiguous run of six geometrically valid cells on each of the first four rows of faces. That is one nominal 60-voxel interval between starter marks. Runs may shift left or right from row to row, so this check does not guarantee a connected passage. The command keeps the alternative when only the preferred proposal fails. If both fail, the command returns 3 without writing a surface. Zero disables the check.

We explored width cutoffs after inspecting errors in the 655 original comparisons. These numbers describe that exploration. Both inputs are the native reruns. We repeated the reference matching with the new chooser and scored a double veto as a stop.

| Cohort | Choice | Coverage | Reverse | Active | Distant faces | Starts with ≥9 connected distant faces |
|---|---|---:|---:|---:|---:|---:|
| [439](../evidence/revised/entry-evaluation.json) | Longer | 57.16% | 94.16% | 399 | 229 / 42,001 | 7 |
| | Minimum width 6 | 56.75% | 95.53% | 385 | 135 / 41,655 | 4 |
| [216](../evidence/revised/entry-external.json) | Longer | 54.33% | 95.97% | 187 | 49 / 18,449 | 2 |
| | Minimum width 6 | 53.98% | 96.29% | 184 | 49 / 18,327 | 2 |

Coverage still exceeded the first proposal on every scroll. Some of the precision gain comes from abstaining. On the 385 shared starts in the first cohort, equal-scroll reverse agreement was 95.60% before and 95.53% after the width check. The largest remaining connected distant region had 36 faces in that cohort and 16 in the other. Inspect the proposal before merging it.

```bash
python -m bench.entry --subset evaluation --cache cache --native output/native439 \
  --fiber output/main-fiber --out output/width439
python -m bench.entry --subset external --cache cache --native output/native216 \
  --fiber output/extra-fiber --out output/width216
```

The [separated selection](../evidence/revised/reserve-selection.json) covers a further 174 starts on 15 previously represented scrolls. Its [internal plan](../evidence/reserve-plan.json) records the six-cell rule before any target scoring in that comparison.

On the [174 new starts](separated.md), Longer gained 17.55 points of coverage against CT accept. The minimum width check lost 0.46 points relative to Longer and removed no distant faces. Keep the default unless the entry width itself matters to your workflow.
