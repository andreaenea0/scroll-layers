# New starts on previously studied scrolls

We selected 174 more locations on 15 public scrolls after exploring proposal choices on 655 earlier starts. None of the three-dimensional CT blocks requested by our tracer at the new starts overlapped its planned blocks at a previous start on the same scan. Each new start also used a separate set of blocks from all the other new starts. The comparison model can read additional blocks. This design tests different places on the same scans. We cannot exclude overlap with public training data.

The [internal plan](../evidence/reserve-plan.json) was recorded after selection and the start of prediction, before scoring any proposal against these references. It fixes the source hashes, primary and secondary comparisons, and the nine-scroll sensitivity analysis. There was no external preregistration. The [selection code](../bench/reserve_sites.py) uses ATLAS geometry, a fixed hash ordering and at most 20 sites per scroll. It checks both the seed centers and coordinates in the ATLAS IDs for 960-voxel separation and distinct 1,024-voxel blocks. It also checks the specified guide boxes. Seven of the earlier 22 scrolls yielded no eligible start.

## A practical choice when both tracers are available

For each common seven-point prompt we ran the [pinned CPU comparison](../comparisons/README.md) and Scroll Layers independently. The [chooser](choice.md) takes the CT accept grid at 0.92 and our fiber-screened grid. **Longer** keeps the grid with more complete central faces. Ties go to CT accept. Only the chosen proposal is scored. This requires both tracers and tests a single extension. It does not show how far repeated extensions can go.

Coverage counts reference points at depths 80 through 200 native voxels and lateral positions 40 through 320, sampled every eight voxels. A match requires distance at most four voxels and a normal cosine of at least 0.8. A stopped start stays in the denominator. The reverse check measures central proposal faces against the reference. It averages only over starts that actually emitted central faces. Both percentages weight scrolls equally after averaging starts within each scroll. The pooled columns count faces directly. A distant proposal is at least eight voxels away irrespective of orientation.

### All 174 starts

| Proposal | Coverage | Active | Reverse | Pooled reverse matches | Distant | Starts with distant faces | Largest connected distant group |
|---|---:|---:|---:|---:|---:|---:|---:|
| Villa 0.50 | 14.82% | 57 | 86.39%* | 5,506 / 5,881 | 7 | 4 | 3 |
| CT refit | 30.38% | 111 | 96.63% | 8,247 / 8,488 | 15 | 7 | 4 |
| CT accept | 40.97% | 145 | 94.67% | 11,174 / 11,458 | 17 | 7 | 5 |
| Scroll Layers default | 62.16% | 165 | 88.91% | 17,240 / 18,271 | 114 | 18 | 39 |
| Scroll Layers fiber | 52.26% | 136 | 90.84% | 13,783 / 14,191 | 59 | 7 | 34 |
| Longer | 58.52% | 156 | 90.93% | 16,062 / 16,588 | 66 | 10 | 34 |
| Longer with minimum width 6 | 58.07% | 150 | 91.08% | 15,897 / 16,420 | 66 | 10 | 34 |

\* Villa emitted a central face on only 13 of the 15 scrolls. Its reverse percentage uses those 13. All other methods emitted somewhere on every represented scroll. All seven methods had zero counted irregular faces.

Longer gained **17.55 percentage points** over CT accept. Coverage increased on all 15 scrolls, ranging from +0.35 to +44.10 points. The 95% paired bootstrap interval was +14.23 to +21.29 points resampling spatial blocks within scrolls and +12.17 to +23.26 resampling whole scrolls, with 10,000 draws each. These intervals describe variation among the available cases. Some scrolls have only one or two observations.

Reverse agreement decreased. On the 145 starts where both returned central faces, CT accept reached 94.67% and Longer reached 94.18%. Pooled across emitted faces they reached 97.52% and 96.83% respectively. PHerc0257 contributed 49 of the 66 distant faces under Longer, on a scroll with only two starts. One start had at least nine distant faces, including a connected group of 34. CT accept had no such start. **Inspect the chosen geometry before extending a real segment.** Resolving the two proposals by length cannot detect every jump between windings.

The secondary test required a contiguous width of six cells on each of the first four rows. Coverage decreased by 0.46 percentage points with a spatial interval of −1.08 to −0.08 and a whole-scroll interval of −1.04 to −0.08. All 66 distant faces remained. On the 150 jointly active starts both policies reached 91.08% reverse agreement. The width check remains optional.

### Nine scrolls with at least eight starts

This subset includes 158 starts. The other six scrolls account for just 16 starts in total. The threshold was specified before scoring.

| Proposal | Coverage | Active | Reverse | Distant / proposed | Largest distant group |
|---|---:|---:|---:|---:|---:|
| CT accept | 43.95% | 133 | 97.00% | 11 / 10,593 | 4 |
| Longer | 58.20% | 141 | 96.98% | 16 / 15,030 | 4 |
| Longer with minimum width 6 | 57.57% | 136 | 97.23% | 16 / 14,867 | 4 |

The gain of Longer over CT accept was 14.26 points, with a spatial interval of +11.07 to +17.70 and a whole-scroll interval of +9.59 to +18.63. Reverse agreement on the 133 common starts was 97.00% for CT accept and 97.01% for Longer. Neither policy had a start with nine distant faces in this subset.

[All starts](../evidence/revised/entry-reserve-records.json) · [Per-scroll tables and intervals](../evidence/revised/entry-reserve.json) · [Selection counts](../evidence/revised/reserve-selection.json)

## Replay

Install the [benchmark dependencies](replay.md) in the main environment and follow the [comparison instructions](../comparisons/README.md#comparison-environment) for the separate CPU environment, sources and weights. Use a fresh destination, substantial disk space and the same cache for both environments. ATLAS shards alone require several gigabytes. The CT cache can be much larger.

```bash
python -c 'from bench.sources import protocol; protocol("cache", fetch=True)'
python -m bench.extra --cache cache --fetch
python -m bench.reserve_sites --cache cache --fetch --prepare
python -m bench.reserve --out output/candidate --cache cache --fetch
PY=.venv-comparisons/bin/python
"$PY" -B comparisons/snapshot.py --environment --fetch-weights
"$PY" -B comparisons/separated.py --out output/control --cache cache --fetch \
  --max-new 1200 --seconds 750
```

The last command limits each invocation to 1,200 additional CT blocks and roughly 750 seconds. Repeat it until all 174 grids are present. It verifies and skips completed results. The candidate command also accepts `--seconds`. Both producers support splitting the ordered list into lanes, for example `--first 0 --step 2` and `--first 1 --step 2`. Score only after all predictions have been saved.

```bash
python -m bench.entry --subset reserve --native output/control \
  --fiber output/candidate/fiber --cache cache --out output/measure-reserve
```

The scorer checks the frozen source hashes, prompt identities and geometry before opening each reference. It writes the per-start records and all comparisons to a new directory.
