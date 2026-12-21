# Ask for a second point where candidate sheets disagree

A smooth surface can move to another layer. Given an initial Point Patch and an independent path from the same seed, [the mark tool](point_marks.mjs) proposes a location for inspection. A person can put a point on the correct sheet, skip it or stop. The goal is to spend attention on places where it changes the choice of surface.

[Results on all eight cubes](point-marks-results.md) · [Original one-mark comparison](point-128-results.md) · [Evaluation code](point_128_test.mjs)

## Method

The suggestions look only at the two original estimates from the CT. On the projected grid, consider sites 28 to 52 voxels from the seed and at least 24 from any previously suggested location. Exclude the outer five voxels of the cube. Multiply the absolute height disagreement, capped at 12 and increased by 2, by the distance to the closest previous request, capped at 48. Take the highest score. A large value cannot tell us which method is right.

A confirmation changes two things.

1. Reweight Point Patch, the joint path and the tangent plane by their compatibility with each additional mark. Start with weights 0.60, 0.25 and 0.15. For each additional click with projected height error (e), multiply each weight by `0.02 + 0.98 exp(−0.5 (e/2.5)²)` and normalize.
2. Enforce all marks on the actual triangulated surface. Solve a small linear system on their triangle weights, with a Gaussian displacement field of width 14 voxels and one basis function per mark. Reject incompatible constraints. A corrected mesh can have long edges. Count and review them. Only the original bounded patch has the six-voxel edge guarantee.

## Boundary correction during the run

The [initial run](https://github.com/andreaenea0/scroll-layers/blob/24327f397c9d7d39e89c3d7d1fdcb0cae1a4f983/recto/winding/point-marks.md) completed 139 A and stopped on 139 B. At one confirmation the annotated depth was 1 and clipping to the cube changed the fitted height to 1.19. We checked the resulting height residuals on that cube. We now restore the triangle constraint after clipping by distributing the residual over its unconstrained vertices. The evaluator's marks are spaced far enough apart for these triangles to be disjoint. No sample, mark, scoring rule or fitted parameter was changed. The new synthetic test includes depths 0 and 127. The other transfer scores have not been seen yet.

## Follow-up fixed on known data

The one-point results for all eight cubes are known. We developed the additional marks on the same two 9B examples. An earlier longer-range correction hurt ink coverage there. With the local correction and reweighting, the two development cases reached 42/47 and 111/122 ink positions within two voxels, against 38/47 and 85/122 without extra marks on matched support. We have not run this follow-up on the other six at plan time. This is a new task on a familiar set.

On every [eligible sample](point-128.md#fixed-transfer-test) ask for up to four further confirmations. **Simulate** a user by choosing the nearest supported non-ink location within 12 voxels in the projection plane. Require at least 16 projected voxels from all existing marks. Break ties in ZYX order. The target height comes from the annotations only after choosing the location. The same marks go to each method. Missing support consumes a request. In real work the annotator has to identify the right sheet. The benchmark supplies that decision.

For direct comparison at all mark counts use positions 16 to 56 voxels from the original point and at least 16 native voxels in 3D from **every** accepted additional mark. Use [the same triangle distances](point-128.md#fixed-transfer-test).

- **Primary.** Give the three remaining scrolls equal weight, pooling both cubes per scroll. Require a larger fraction of ink positions within two voxels after all available confirmations than both the original one-point output and the same local corrections applied to Point Patch alone.
- Show coverage at each number of accepted marks, carrying the last fit forward when marks run out. The two path controls also receive the same corrections. Report all-support results, misses beyond eight, the number of prompts that could be answered, long edges and per-crop losses.

After [acquiring the eight files](point-128.md#reproduce) run these commands from the repository root.

```sh
node recto/winding/point_128_test.mjs --test
node recto/winding/point_128_test.mjs samples128 first --marks
node recto/winding/point_128_test.mjs samples128 rest --marks
```

All counts refer to geometry at labeled locations. No human performance, transcription or identity verdict follows from this simulation. Credit the Vesuvius Challenge, Kaymue-commits, C. Thomas, S. Chicoineau and Zeel Patel. [Terms and attribution](point-128.md#reproduce).
