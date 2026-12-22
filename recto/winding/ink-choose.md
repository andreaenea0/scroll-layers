# Choose among fitted sheets with an approximate click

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
