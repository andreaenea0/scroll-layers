# Follow ink supported by a second part of the sheet

[Ink Hunt](ink-hunt.md) can return a single editable TIFXYZ by looking for **separate groups of responses at a consistent depth**. An isolated bright spot can otherwise dominate. This option uses one unmodified [Argus v3](https://huggingface.co/ruiconte/argus-v3) field. If desired, Reader V4 renders the chosen grid **once** in both directions. Its predictions have no effect on the selection.

```sh
python3 -m recto.winding.ink_hunt block.npy pick --weights cache/argus-v3.pth \
  --first ridges --reread-v4 cache/reader-v4.pth --fetch-weights
python3 -m recto.winding.ink_ridges
```

See the [setup, coordinate and map conventions](ink-first.md#reread-a-real-surface). Omit `--reread-v4` and its path to use only Argus. Ridges considers up to three hypotheses and overrides the normal output limit. It writes one proposal or returns an empty list in `candidates.json` if no supported candidate exists. Its `vote_rank` in the optional reading report is null because the hypotheses differ from Vote. The second command checks the solver on two artificial sheets 24 voxels apart, a compact distractor and both depth directions.

[Compare all seven first choices](ink-first-results.md)

## How to choose a surface

1. On the score grid, sample local maxima through depth with valid neighbors. Interpolate the maximum and use the physical positions of the smoothed surfaces that the model saw.
2. As in Vote, find up to three modes and trace from each. On each proposed surface keep peaks within six voxels of the grid. For each peak, estimate a local shift from the weighted residuals of **other** peaks more than 32 chart pixels away on the score lattice. The weights rise smoothly to a Gaussian envelope at 48 pixels. Local concentrations can still influence the original mode and all sources of evidence may be correlated.
3. Keep the same vertex mask and anchor. Limit movement to three voxels, taper to zero near holes, the crop boundary, the mark and steep edges. Select the grid with the largest sum of peak weights times distant support times agreement with the displaced grid. In a tie retain the earlier mode. [Source](ink_ridges.py)

This tests the consistency of a response across space. A lone short trace can get little support. Two sheets can carry ink at similar depths. **Check the surface in CT before extending it.**

## Additional first-surface test

We added this comparison after the [profile alignment result](ink-register-results.md) and **before measuring any first-surface predictions on these panels**. The first six methods, original metric, thresholds and primary decisions from [the earlier plan](https://github.com/andreaenea0/scroll-layers/blob/fb036b26c635dfb7cf954f402117d4570cf3594e/recto/winding/ink-first.md) stay fixed. Ridges is a separate secondary test on all 36 interiors. We have seen other ink and geometry results on these same panels.

Use the same [evaluator](ink_first.py), including float32 export to native XYZ before sampling. The predictor receives only the raw CT for each crop. For Ridges, evaluate Reader V4 on the single selected surface. An empty proposal reaches zero positions. Require the average precision on reached points times the fraction of labelled ink reached, at four voxels, to exceed Vote in the equal-panel mean and on at least two panels. Include the same counts, two- and eight-voxel results and comparisons against the other first choices, even if Ridges loses. A win against Vote alone does not establish a win against all competitors or an ability to transcribe.

```sh
python3 -m recto.winding.ink_first first --fetch cache \
  --weights cache/argus-v3.pth --v4 cache/reader-v4.pth --ridges
```

The optional `--save-scores` caches the local four-voxel score arrays produced during new inferences for later experiments. It has no effect on the score. Use a fresh directory, or resume a partial run with the same code and settings.

[Data and model credits](ink-first.md#credits) · [Data terms](../../DATA_SOURCES.md). Public scans and their derivatives are CC BY-NC 4.0. Original code is MIT.
