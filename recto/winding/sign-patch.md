# Can one oriented mark recover the shape of a sign?

The [first sign test](ink-signs-results.md) needed a known surface to read out a 3D score. We now ask whether an operator who can locate and orient a sign still needs to trace the surface across it. This separate, guided method directly renders CT on a new patch and on a flat tangent plane. The same frozen reader sees each.

This plan precedes the real runs of [the curved patch solver](axes_patch.py) on these signs. We have already used the 52 signs to evaluate other methods and checked box sizes, availability of central points, scale and orientation. These are development data. The solver has passed [four synthetic cylinder tests](test_axes_patch.py). A separate 850 × 850 stress case reached a 90th percentile error of 3.86 voxels, above the 3.5 limit used for the rectangular tests.

## Inputs and controls

Use every one of the [52 known signs on five scrolls](ink-signs.md#inputs). Simulate an ideal oriented mark with the published center, two tangent directions and the physical dimensions of the box. Sample the center and points four canvas pixels either way along each axis to estimate the local frame. Orient the axes down and right in reading order. Multiply each side by its local voxel pitch. The operator would have to provide comparable information. The aspect ratio and placement alone could favor the correct identity.

Export those numbers once. Pass them and the native CT to a separate process. Supply **no other surface positions, holes, normals, reference images or sign labels** to that process. Use physical voxel units for the patch, extend the region for context by at least 48 voxels per side, round the full view up to multiples of 32 and use the central part for scoring. Keep the aspect ratio, with 128 pixels along the long edge.

- **Plane.** Render a flat sheet at the mark.
- **Curved.** Match neighboring CT profiles, integrate the displacements while holding the center and compensate for foreshortening. This models one graph over the initial plane. Foldbacks can fail.
- **Constant.** Give the same classifier featureless images of the same dimensions.

For the first two, sample trilinearly along the estimated normals and run the [Argus v3](../../DATA_SOURCES.md#ink-from-raw-ct-crops) reader on two opposing 17-plane views as in the known-surface test. Average their scores. No tuning on letter classes, selecting a preferred solution by eye or dropping failures. Count any reconstruction failure as a constant image. Preserve the same [photograph-trained judge, labels and permutation test](ink-signs.md#one-frozen-judge).

## Decision

Require all of the following before calling this useful for distinguishing the published signs.

1. With equal weight per scroll, the curved patch must place more than 70% of pairs correctly, beat both controls and give one-sided p below 0.05 against the 10,000 within-canvas shuffles.
2. It must beat the plane on at least three of the five scrolls.
3. Its first choice among 24 letters must be correct for at least 15 of 52 signs and more often than for the plane.

Report all three methods, the per-canvas counts, author-box and prize subsets, and geometry errors separately. A secondary sensitivity check moves the mark four voxels along the initial normal, testing both directions. The labels and sizes are reused. Success cannot establish automatic spotting, human reading performance or the existence of new text. The [credits and license terms](ink-signs.md#inputs) of the original set apply. Only source and aggregate outcomes will be shared.

## Run the comparison

Follow the [CPU setup](ink-cube.md#quick-check-on-pherc-841) and the [pinned O5 control](ink-signs-control.md#reproduce-the-control). Keep the same Python environment, reader import path and weights. Run these commands from the root of Scroll Layers.

```sh
python3 -m recto.winding.test_axes_patch
python3 -m recto.winding.test_patch_reader
python3 -m recto.winding.patch_marks sign-cache marks --fetch
python3 -m recto.winding.patch_panel marks views --ct-cache native-ct \
    --weights cache/argus-v3.pth --fetch
python3 -m recto.winding.patch_score sign-cache views judge/icdar_train.py judge
```

[Export](patch_marks.py) uses the licensed release and writes only the scroll name and oriented marks. [Reconstruction](patch_panel.py) can run separately, without the sign cache or judge. It resumes existing outputs in `views`. Keep that folder specific to one input and version. Optionally select canvases with `--canvas 4` etc. The default CT cache can use several GB. The original run kept a bounded set of public CT blocks in memory with prefetch. Both use the same trilinear sampler. [Scoring](patch_score.py) needs all six sets of outputs. Keep the local arrays private and respect the [data terms](ink-signs.md#inputs).

For each method, the solver extends the target dimensions by 96 voxels, rounds each up to a multiple of 32 then adds an eight-voxel interpolation margin on every side. The [reader](patch_reader.py) interpolates native coordinates and unit normals, samples at unit spacing, and returns scores in display order. We also evaluate the absolute component of the displacement from the reference along the reference normal, matching normalized in-box pixel centers. This can miss tangential errors, so we include the median Euclidean error. Geometry summaries use only the positions with valid reference coordinates. All pixels, including those without a valid reference, still enter recognition.

## Use the solver directly

In Python the simplest call needs a function that converts N × 3 **ZYX** positions to N CT intensities. Supply the center and two tangent vectors in the same frame. Give the physical height and width in native voxels. Estimate the directions pointing down and right on the page. The three vector components for each are always Z, Y, X.

```python
from recto.winding.axes_patch import patch
from recto.winding.patch_reader import render

zyx, normals = patch(sample, center, down, right, height, width)
mark = dict(center=center, axes=[down, right], size=[height, width])
ink, surface_zyx = render(mark, sample, read)
```

The first call only fits geometry. The second runs the entire fit with context and a callable such as [Argus](ink_argus.py). Each returns up to 128 samples along its longest side. The normal of `patch` follows the ZYX cross product. The stack in `render` starts with its opposite and evaluates both sides.
