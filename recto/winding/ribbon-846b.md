# Two lines on PHerc. 846B with five marks between them

A sign at the location of a click has a large advantage. Can a single grid between five clicks preserve the shapes of many letters away from the clicks?

**Development test.** Use [David de Meij's published page](sign-846b.md) and its first densely annotated pair of lines, 2 and 3. We chose the area using the public positions. We know the outcomes with the full mesh and have optimized geometry on this area. These rules precede reading the reconstructed ribbon or testing its letter shapes. No attempt to read unpublished text.

## What enters reconstruction

One fixed camera in native ZYX on the 20250804142305 acquisition, down towards decreasing Z and right approximately towards decreasing X. Five rounded points from the public mesh near the transverse section Z = 6656 set the target. Their intended camera column positions are −1280, −640, 0, 640 and 1280 voxels. They are all within two voxels of the same Z section. The reference mesh, ink, sign identities, box locations and individual sign orientations stay outside the fit and reader.

Use a 1,088 by 3,584 voxel rectangle in that chart. From quarter-resolution CT, estimate pairwise shifts of depth profiles, integrate a smooth graph and move it toward a signed intensity edge. Initial splines reached 4.88% of the reference vertices within four voxels, profile integration 41.13%, edge refinement **69.05%**. The first and last eighths remain especially difficult. Keep this last graph for reading. A native-resolution refinement improved median depth error slightly in pilot work but failed to raise the four-voxel coverage.

## What the judge can see

- Use the **single graph** over the full rectangle for all 16 sure signs, eight on each line. Include partially covered boxes. No per-sign adjustment of the grid, no search for a better offset and no choice of reader by site.
- Flatten the graph from its metric. Sample the native CT at 18 offsets around each estimated point, run the frozen Argus v3 reader from both sides in overlapping windows and average the two scores. Repeat with the same grid displaced **−12 and +12 voxels** along its local normal. Use identical input support in all three views for the comparison. Where any required native sample is unavailable, mask the pixel. Report support.
- Only after producing the fields, project each published box through the original reference coordinates into the chart. Discard its depth, sample the predicted image and use the [frozen O5 sign judge](ink-signs.md#one-frozen-judge). The reference supplies box locations and orientation to evaluation. We do not test automatic discovery of the letters. Compare with constant images of the same aspect ratios. Report full-mesh and hand-mask controls.
- Score all pairs of distinct identities, also separately within each line and for the 11 signs credited to Koenders and the Vesuvius Papyrology Team. The primary comparison pools both lines as a single canvas. Require **over 70%** correct pair assignments with one-sided permutation p below 0.05, better than **both** displacements and the constant control, and **at least four of 16** first choices correct among 24 letters. Report the full denominators. The pair comparisons share letters and the same underlying image.

This tests preservation of known sign shapes on a continuous estimate. A sign response alone cannot establish that the estimate followed the intended winding. The WSM v3 annotations use reader-assisted views. [Source, limitations and CC BY-NC 4.0 terms](sign-846b.md). Credit David de Meij, Brian Koenders, the Vesuvius Papyrology Team, Vincent Lemonnier, HercuLabels, Angelotti et al., the Vesuvius Challenge, the Argus contributors and Chase Hendrick for the classifier.
