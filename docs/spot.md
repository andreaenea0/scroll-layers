# Check a continuation before merging it

When two traces overlap at the start and disagree farther out, open one marked location in a native CT slice. Inspect the path back to the original edge. If the proposed face crosses a gap or follows the wrong layer, set the extension aside. A correct point alone cannot establish that the entire extension is sound.

## On a pair of existing predictions

Use the [same inputs as choose](choice.md). Both must come from the same seven positions, acquisition and direction.

```bash
scroll-layers check-edge --first ct-accept.tifxyz --extra cautious.tifxyz \
  --out output/review
```

You can substitute `--native-grid RUN/records/START_ID/grid.npz` for `--first`. The output is a new directory. No CT or reference mesh is read by this command.

* Open `candidate.tifxyz` in the matching VC3D volume. The selected grid is an intact proposal from the longer rule.
* Load `inspect.json` as a point collection. The point marks the center of a face. It is a standalone location for cross-section review. The [object-store exporter](vc3d.md) expects vertex markers.
* If the trace breaks away from the papyrus, **discard it or review the remaining geometry** in `if-rejected.tifxyz`. This file has a 70-voxel neighborhood removed in nominal chart units. It also removes unanchored faces. It contains no inferred replacements. If there are no central faces left there is no such file.
* `report.json` records the choice, coordinates and face counts. With no central face to check, exit code 3 means stop. There is no marker.

For each central face, the tool finds the four alternative faces with nearest centers, then approximates the closest surface point on those bilinear patches. It ranks the distance d to the alternative and its absolute component s along the candidate normal by log(1 + d/5) + 0.35 log(1 + s/3). If the other surface is short, d can mostly reflect lack of overlap. Ties favor the middle of the far edge. The same fallback applies when there are no alternative faces.

## One simulated decision per active start

We generated all review locations without the evaluation references. We then asked what would happen if a reviewer rejected a face precisely when its center was six or more native voxels from the target. This assumes a perfect binary answer and gives the algorithm no target coordinates. The [internal plan](../evidence/spot-plan.json) records our choices after development on the 439 starts. We already knew the unreviewed results on the 216 and 174, including a serious PHerc0257 error. We froze the new markers for both groups before scoring their decisions. These simulations do not measure human accuracy or effort.

Coverage includes every start, including stops. Reverse agreement averages over active starts in each scroll. Both give each scroll equal weight. Matched and distant are pooled counts on the proposed side. Matching requires distance ≤4 native voxels and normal cosine ≥0.8. Distant means ≥8 native voxels. Clusters count starts with at least nine edge-connected distant faces. See [the underlying comparisons](choice.md).

| Starts | Location | Rejected | Coverage | Reverse | Matched / proposed | Distant | Clusters |
|---|---|---:|---:|---:|---:|---:|---:|
| [439 development](../evidence/revised/marker-evaluation.json) | Unreviewed | 0 | 57.16% | 94.16% | 40,647 / 42,001 | 229 | 7 |
| | Central | 7 | 57.15% | 95.27% | 40,639 / 41,883 | 135 | 4 |
| | Far edge | 10 | 57.00% | 95.31% | 40,502 / 41,732 | 134 | 4 |
| | Priority | 19 | 56.91% | 95.42% | 40,445 / 41,520 | 68 | 2 |
| [216 other scrolls](../evidence/revised/marker-external.json) | Unreviewed | 0 | 54.33% | 95.97% | 17,921 / 18,449 | 49 | 2 |
| | Central | 3 | 54.22% | 96.50% | 17,879 / 18,365 | 29 | 1 |
| | Far edge | 6 | 54.10% | 96.44% | 17,820 / 18,290 | 28 | 1 |
| | Priority | 5 | 54.15% | 96.40% | 17,847 / 18,330 | 27 | 1 |
| [174 separated](../evidence/revised/marker-reserve.json) | Unreviewed | 0 | 58.52% | 90.93% | 16,062 / 16,588 | 66 | 1 |
| | Central | 3 | 58.46% | 92.40% | 16,039 / 16,483 | 31 | 1 |
| | Far edge | 4 | 58.33% | 92.55% | 16,024 / 16,483 | 47 | 1 |
| | Priority | 3 | 58.45% | 91.04% | 16,031 / 16,466 | 38 | 1 |

There were 399, 187 and 156 markers respectively. A uniform random face, averaged over five predetermined draws per start, leaves 104.6, 43 and 52.6 distant faces. The central policy wins on the 174 in both distant counts and coverage. Choosing by disagreement has no consistent advantage over checking the center. Only 18 starts across all three sets had a priority point within four voxels of the other grid. None of those starts had a distant face. This is too little evidence to infer safety from agreement.

The PHerc0257 proposal shows why a negative decision needs follow-up. At `PHerc0257-x04481-y03909-z14662`, the priority marker is 6.15 voxels from the reference. Trimming leaves 50 central faces with zero matches and 27 distant faces. A threshold of eight would pass this marker. Using thresholds of four or eight in the full separated set leaves 38 or 60 distant faces respectively. The corresponding counts on the other 216 are 16 and 30.

### Discard the whole extension after a negative answer

We computed this stricter alternative **after** seeing the trim results. Set all four scores of each rejected start to zero, retaining the start in the coverage denominator. This keeps fewer correct faces and can sharply reduce large errors. Reverse agreement can rise simply by abstaining on difficult starts.

| Starts | Active after discard | Coverage | Reverse | Matched / proposed | Distant |
|---|---:|---:|---:|---:|---:|
| 439 | 380 | 55.66% | 96.49% | 39,582 / 40,517 | 22 |
| 216 | 182 | 53.70% | 96.68% | 17,697 / 18,165 | 24 |
| 174 | 153 | 58.10% | 94.50% | 15,880 / 16,241 | 11 |

## Reproduce

Use the original grids from [the two main comparisons](choice.md) and [the separated comparison](separated.md). Keep the same cache and use fresh output directories. Run preparation for all three sets before scoring.

```bash
for phase in prepare score
do
  python -m bench.spot_trial "$phase" --cache cache --subset evaluation \
    --backend output/native439 --fiber output/main-fiber --out output/check439
  python -m bench.spot_trial "$phase" --cache cache --subset external \
    --backend output/native216 --fiber output/extra-fiber --out output/check216
  python -m bench.spot_trial "$phase" --cache cache --subset reserve \
    --backend output/control --fiber output/candidate/fiber --out output/check174
done
```

Each `results.json` includes the digest of the saved requests, per-scroll scores, threshold sensitivity and paired spatial resampling intervals. Each `records` entry contains a marker or null, a rejection flag, and the original tuple of coverage, matched count, proposed count and distant count. A null marker distance denotes no finite match within the metric search range. Rejected starts also include the scores after trimming.

To test actual TIFXYZ and marker interchange, use the public PHerc1447 example or check the full set in temporary directories.

```bash
python -m bench.spot_example --cache cache --backend output/native439 \
  --fiber output/main-fiber --out output/review1447
python -m bench.spot_example --cache cache --backend output/native439 \
  --fiber output/main-fiber --verify-all
```

For the other sets, supply `--subset` and the matching backend and fiber paths above. The example returns 151 proposed central faces and 114 after a hypothetical rejection. We checked all 829 starts for consistency with the study, including 87 stops. The comparison tests serialization and marker placement. It does not evaluate the operator.
