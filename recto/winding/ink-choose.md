# Choose among fitted sheets with an approximate click

**The approximate click failed our test as a replacement for the guard.** It helped on 841 but made a new severe error on each panel. In both of these corridors the most reliable first suggestion was the [highest ranked sheet before any click](ink-window.md).

[Try the selector](#pick-a-different-sheet-locally) · [All choices](ink-choose-results.json) · [Scores for each offset](ink-window-results.json) · [Prior guard](ink-cycle-results.json) · [Original protocol](https://github.com/andreaenea0/scroll-layers/blob/80fc2a1ed12d7b2a2e7013d56b54331e6ea77e69/recto/winding/ink-choose.md)

## Result at 16 locations with five shifts each

Each of the two panels has eight simulated clicks with shifts of 0, ±2 and ±4 native voxels. All rows use the full corresponding panel, even when the requested point is near one end. Severe means under 40% of sites reached. The third coverage column counts only positives. Largest is mean largest connected area. The last column includes missing samples.

| PHerc. | Rule | Severe | Zero hits | All sites | Unshifted sites | Ink | Largest (mm²) | >8 or missing |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 841 | Click + ink | 1 | 0 | 89.55% | 91.52% | 90.06% | 14.086 | 1.94% |
| 841 | Nearest proposal | 6 | 1 | 79.33% | 91.31% | 80.56% | 12.438 | 10.98% |
| 841 | Click + layout | 5 | 0 | 81.61% | 91.31% | 82.78% | 12.795 | 8.51% |
| 841 | Prior M7 guard | 2 | 0 | 87.10% | 91.42% | 87.50% | 13.691 | 4.27% |
| 841 | Same free choice throughout | 0 | 0 | 91.59% | 91.59% | 92.21% | 14.421 | 0.29% |
| 500P2 | Click + ink | 7 | 1 | 67.78% | 71.36% | 73.53% | 15.349 | 14.96% |
| 500P2 | Nearest proposal | 7 | 1 | 68.35% | 72.22% | 73.24% | 15.489 | 14.86% |
| 500P2 | Click + layout | 7 | 1 | 68.35% | 72.22% | 73.24% | 15.489 | 14.86% |
| 500P2 | Prior M7 guard | 6 | 0 | 69.92% | 71.81% | 75.07% | 15.829 | 12.40% |
| 500P2 | Same free choice throughout | 0 | 0 | 79.59% | 79.59% | 86.70% | 18.303 | 2.10% |
| Both | Click + ink | 8 | 1 | 78.66% | 81.44% | 81.79% | 14.718 | 8.45% |
| Both | Nearest proposal | 13 | 2 | 73.84% | 81.77% | 76.90% | 13.963 | 12.92% |
| Both | Click + layout | 12 | 1 | 74.98% | 81.77% | 78.01% | 14.142 | 11.68% |
| Both | Prior M7 guard | 8 | 0 | 78.51% | 81.61% | 81.28% | 14.760 | 8.34% |
| Both | Same free choice throughout | 0 | 0 | 85.59% | 85.59% | 89.46% | 16.362 | 1.20% |

Combining ink and click reached more positives and made fewer severe errors than either of the two clicked controls across the 80 requests. Against the previous guard, it still had eight severe misses, coverage fell on **36 of 80** requests, and the mean for unshifted clicks dropped slightly. At one location it found no eligible proposal. The free choice is one and the same output for all 40 trials per panel. That is two successful choices, not 80 independent successes.

### Every severe case for either the guard or the new selector

| PHerc. | Site | Shift | Chosen offset | Guard coverage | Selector coverage |
|---|---:|---:|---:|---:|---:|
| 841 | 58048 | 4 | 0 | 91.72% | 13.84% |
| 841 | 83861 | -4 | -6 | 0.02% | 91.04% |
| 841 | 110539 | 4 | -12 | 12.53% | 91.59% |
| 500P2 | 105171 | 0 | -12 | 14.49% | 13.78% |
| 500P2 | 105171 | -2 | -12 | 14.35% | 13.78% |
| 500P2 | 105171 | 2 | -12 | 13.44% | 13.78% |
| 500P2 | 105171 | -4 | -12 | 13.61% | 13.78% |
| 500P2 | 606 | -4 | — | 78.91% | 0.00% |
| 500P2 | 96788 | -2 | -12 | 13.55% | 13.78% |
| 500P2 | 96788 | -4 | -12 | 13.26% | 13.78% |

The same 500P2 candidate at offset −12 accounts for six of the eight severe errors. At site 606 with shift −4 no proposal passed the distance gate. On 841, moving the click at site 58048 by four voxels made the selector switch to the central level.

### Three separate central clicks

| PHerc. | Offset | Distance to click | All sites | Ink sites | Largest (mm²) | >8 or missing | Adjusted AP |
|---|---:|---:|---:|---:|---:|---:|---:|
| 9B | 12 | 0.634 | 45044 / 56985 | 16991 / 17631 | 3.796 | 77 | 0.85920 |
| 500P2 | -6 | 4.816 | 234033 / 294062 | 72409 / 83517 | 18.303 | 6181 | 0.65464 |
| 841 | -6 | 2.027 | 156074 / 171434 | 30352 / 34162 | 14.298 | 664 | 0.66665 |

On 500P2 the selected sheet passes 4.82 voxels from the click, outside the four-voxel evaluation tolerance. For an exact point constraint use [Ink Phase](ink-phase.md). This cached selector can offer a different grid quickly when the initial choice looks wrong. The number of tests here is too small to estimate how often real users would want that change.

## Original study design

A small change in the starting point can change the layer that an algorithm follows across the entire page. [The stability test](ink-cycle.md) missed eight severe failures. Can we separate the tracing step from the choice of a sheet?

Keep the [Ink Window candidates](ink-window.md) fixed. They were fitted in a corridor of selected CT boxes before using a click. At this point we know the 9B ranking and accuracy, part of the unscored ranking on 841, and the previous one-mark scores on all three panels. We are fixing this selection rule before checking how well **any** of the new proposals cover the reference on 841 or 500P2. These are development tests on material already used to study failures.

## Decision rule

1. Given one native click, locate its tangent coordinates on each of the 21 grids that successfully formed. Use the same coordinates on all grids. Interpolate the depth of the enclosing quad bilinearly. Exclude missing quads. Let `d` be the absolute difference in native voxels along the fixed camera axis. The click supplies neither a normal nor the ink class.
2. Allow `d ≤ 9`. Maximize `contrast × box_coverage⁴ × exp(−0.5 × (d/5)²)`. This downweights large discrepancies while allowing a few voxels of error in both the click and the fit. Ties follow the original order of generation. Use a single choice. Neither the geometry nor the scores change when the click moves. No supported choice means zero hits, zero continuous area, zero adjusted AP and the entire panel beyond eight.
3. Controls choose the nearest eligible proposal, the best box coverage times the same exponential factor with no contrast (same fourth power), and the click-free winner from Ink Window. Also compare with the previously scored [one-click phase guard](ink-cycle.md). An approximate request can land several voxels from the chosen surface. Return that distance and the selected sheet for inspection. This is a selector, with no constraint that the output must pass through the click.

## Fixed sample and checks

Use all 80 requests in the phase guard test, including the precise clicks and all shifts of two or four voxels. Reuse its original four-voxel coverage, positive coverage, largest connected area and beyond-eight convention. Report the two panels and all failures. **Require fewer than eight severe misses, greater mean coverage across the 80 requests and no reduction at the 16 unshifted locations**, compared with the guard. As before a severe miss means less than 40% of sites reached. To attribute an advantage to contrast, also require higher mean ink coverage and fewer severe misses than each of the two clicked controls.

Add the original precise central positions with no shift on all three scrolls as a distinct check. Report the same geometry measures and adjusted AP with the same Reader V3 as in [Read One](read-one.md). Use the same contrast and distance rule. Markers and box origins come from public geometry. They do not measure where a real annotator would click. The 80 requests repeat two small pieces of material.

[Source credits](../../DATA_SOURCES.md) · [Evaluation data](ink-phase.md) · Original code MIT. Data and derived measurements CC BY-NC 4.0. No imagery, geometry or transcription is distributed.

## Pick a different sheet locally

Use [Ink Window](ink-window.md#try-a-local-volume) once. Run the selector on its output folder `review`, substituting a native XYZ **inside the requested boxes**. The first run of Ink Window writes a small `camera.json` in addition to the precomputed levels.

```sh
python3 -m recto.winding.ink_choose review chosen --xyz '3440,3282,8928'
```

The selector reads the stored proposals without loading a model or resampling the scan. Use a new destination for each click. Open `chosen/surface.tifxyz` in VC3D and check `ink.tif` together with `valid.tif`. If no proposal passes the distance limit, the output contains only `selection.json`. This file also records disagreements between selection rules. The example coordinates are illustrative and must be replaced for a different scan or region.

To evaluate the selected sheets on the three fixed panels, start with the folders from [the 21-level reproduction](ink-window.md#reproduce-the-fixed-comparison), the same installation, and the same cache and reader paths.

```sh
python3 -m unittest recto.winding.test_window recto.winding.test_choose
for name in PHerc0009B PHerc0841 PHerc0500P2
do
    python3 -m recto.winding.ink_choose_testbed "$name" "$name-window" --cache cache
done
```

In each `choices-test.json` the first request is the central position. For the other requests join `site` and `shift` within each panel against [the original trials](ink-cycle-results.json). Use each rule's offset as the key into `scores`. All levels from the previous test stay fixed.

[Selector](ink_choose.py) · [Evaluation](ink_choose_testbed.py)
