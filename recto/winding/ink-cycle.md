# When one mark admits more than one sheet

[One mark on PHerc. 841](ink-phase-results.md#sensitivity-to-where-a-person-clicks) exposed a severe failure. Moving that mark by four voxels changed the unwrapped layer across most of the panel. The local peak under the new click looked stronger. The largest reference patch shrank from 14.475 to **2.475 mm²**.

Add `--stability` to the [local M7 command](ink-phase.md#run-on-local-data) to check five phase choices and report disagreement. This experimental option is off by default. A split is a reason to check a **second location in the CT**, even when a correction is proposed. Silence cannot certify the layer.

## Decision

Keep the same CT, original estimated shape and physical click. Recenter only the M7 analysis window by −4, −2, 0, +2 and +4 voxels. Express all five estimates in the original coordinate frame. The [code](ink_cycle.py) takes the following steps.

1. Keep estimates pointing to the same local M7 crest, with a tolerance of two voxels.
2. Count how many of those estimates support each solution, including itself. Two solutions agree when they differ by more than four voxels on less than one quarter of the supported original graph.
3. Flag a split when a competing solution has at least two votes, is on the same local crest, and disagrees with the center. Replace the center only if that competitor also needs less than half the spatial variance of the original displacement. Choose the qualifying solution with lowest variance. Apply the original mark constraint.

This assumes that a change in layer can cause a large, spatially inconsistent deformation of the CT estimate. It can miss a jump to a parallel face. It can also prefer a smooth wrong fit over a sharply bent sheet.

## Development result

We designed the condition **after examining the failure**. At the +4 displacement on 841, a simple majority chose the wrong branch three to two. The less variable alternative reached **90.32%** of sites within four, up from 16.01%, with 14.194 mm² in the largest region. At +2 the guard also flagged a split and kept the successful grid. It kept the other eight M7 grids for these two original locations. The original published score stays unchanged.

## New locations fixed before scoring

Use the [same two M7 panels](ink-phase.md#locked-transfer-and-comparison), with eight other simulated locations on each panel. Use NumPy default_rng with seed 20261222 separately on each, permute known eligible sites with 32 voxels of CT margin, and accept in order at least 96 voxels from the original point and all earlier accepted locations. No filtering by contrast or ink. Use all five displacements per location, including zero, giving **80** single-mark reconstructions. They reuse the same material.

Compare the guarded result to the original M7 result. Score all reference positions across that panel even when the mark is off center. Record fraction within four voxels, ink coverage, largest continuous area and errors over eight voxels including missing. A severe miss covers **less than 40%** of all positions within four. For the guard to help, require fewer severe misses, greater mean coverage across all trials and no lower mean at zero displacement. Report the cases that get worse, and the number of severe misses without a split warning. This evaluates other starting points on known material. No new reader or use of labels during prediction.

```sh
python3 -m unittest recto.winding.test_phase recto.winding.test_cycle
for name in PHerc0841 PHerc0500P2
do
  python3 -m recto.winding.ink_cycle_testbed --fetch cache --panel "$name" --out stability
done
```

[Experiment code](ink_cycle_testbed.py). Reuse the [one-mark setup and data credits](ink-phase.md). Missing input data are errors. No image, new reading or mesh is distributed. Original source code under MIT and measurements under CC BY-NC 4.0.

## Results at 16 other locations

The guard changed **one** of 80 outputs. At site 58048 on 841 with displacement +4 it increased coverage within four from 27.63% to 91.72%. The other two split warnings were on successful fits and left the grids unchanged. No case got worse. All 80 trials completed, including all auxiliary fits.

| Panel and method | Severe misses | Without warning | Within 4 | Ink within 4 | Largest region, mm² | Beyond 8 or missing |
|---|---:|---:|---:|---:|---:|---:|
| 841 original | 3/40 | 2 | 85.49% | 86.76% | 13.439 | 5.62% |
| 841 guarded | 2/40 | 2 | 87.10% | 87.50% | 13.691 | 4.27% |
| 500P2 either | 6/40 | 6 | 69.92% | 75.07% | 15.829 | 12.40% |
| Both original | 9/80 | 8 | 77.71% | 80.92% | 14.634 | 9.01% |
| Both guarded | 8/80 | 8 | 78.51% | 81.28% | 14.760 | 8.34% |

Means over trials. The warning column uses the same split detector for both results. Across the 16 **unshifted** trials both methods reached 81.61% on average, with one severe miss. The three numerical conditions passed. The gain comes from just one location, and the detector missed **every remaining severe failure**.

* On 841, site 83861 at −4 and 110539 at +4 admitted two crests roughly 8–10 voxels apart. The current detector intentionally compares only branches sharing the same local crest.
* On 500P2, site 105171 failed at zero, −2, +2 and −4. Site 96788 failed at −2 and −4. In two of these failures, all five local crest selections lay within a single voxel.
* A diagnostic after scoring flagged any trial where one auxiliary grid disagreed with the center on at least 25% of the support. It would have detected six of eight remaining misses and flagged 34 other outputs too. It is not used to select the result.

[All 80 measurements](ink-cycle-results.json) retain the original eligible-site indices and both arms. The five shifts per location are correlated, as are different trials on the same panel. A mark may be accurate at the clicked position while the surface follows the wrong material elsewhere. Always check the chosen layer at a distance.
