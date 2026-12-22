# Where should a tracer place the second mark?

A first click on a sheet is often enough to propose a local surface. At a tight contact the trace can follow a neighbouring face. The next click costs human time. Here the tracer receives a suggested inspection location and can confirm a point on the desired face or skip. The question is whether choosing **where** to ask helps at the same mark budget.

[Results and VC3D use](ink-steer-results.md) · [Guide](ink_steer.py) · [Evaluation](steer_score.py) · [Input panels](ink-panels.md)

## Rule before scoring

Compare three traces from exactly the same point in a native 256³ crop. Use [Ink Trace](ink-trace.md) as the current grid. Compute its signed displacement from the fine Ink Cube field and the profile-aligned trace. Smooth and center both displacements at the initial click. Estimate the covariance of depth errors as a Gaussian spatial kernel pinned at the first click, plus the two products of displacements times the spatial kernel. These are engineering assumptions. The scale of the kernel is 88 voxels, and the unexplained error scale is 2.5 voxels.

At three radii (48, 72 and 96 voxels) and 16 directions, keep the grid vertices nearest these locations in the central 192³. Pick the vertex that would most reduce integrated variance under this model. A confirming mark can change the surface in either direction. Propagate its displacement in proportion to covariance with the mark. Fix both marks, check the maximum edge and keep connected quads. A skipped or rejected mark leaves the first surface unchanged.

## Comparison

Use the [same 36 nonoverlapping interiors](ink-first-results.md) on PHerc. 9B, 500P2 and 841. We know the outcomes of earlier ink and surface methods here and have tried synthetic displacements in the 841 demo. This is a new correction experiment on development data.

- Simulate the first click by selecting the reference site closest to the cube center among the scored positions. No ink status is used. Calculate **all** choices before consulting the remaining reference locations.
- For each request, simulate a perfect operator who finds the reference point nearest the requested position in the two chart directions, within eight projected voxels. Ignore distance in depth when choosing. If it is absent or the fit refuses it, spend the attempt and retain the original. Do not retry at another location.
- Compare one click alone, the proposed second click, and **the exact expectation for one uniformly random second click** over the same candidates. Give every second click the identical correction procedure. Count all 522,481 reference positions, including marks. Report sites within two and four voxels, over eight and sixteen or missing, ink within four, support and accepted attempts. Measure along the camera depth through each site after exporting coordinates to native float32.
- Call selection an improvement only if the guided attempt both increases the fraction within four voxels and decreases the fraction over eight or missing relative to **each** control. Average the three scrolls equally. Also show counts by scroll and by crop. This tests ideal corrections. Correctly identifying the face and the time it takes a person are separate questions.

## Reproduce

From the repository root with the [CPU requirements](hunt-demo.md#install):

```sh
python3 -m recto.winding.steer_score cache --fetch > mark-results.json
```

No reader weights are used by the geometry. The cases come from [HTC682](https://github.com/HTC682/ink-in-3d/tree/e6c80d47f83d19d056ad8aad7da31a146c3afa03), with CT and surface data from the Vesuvius Challenge. [Sources and terms](../../DATA_SOURCES.md). Original code MIT, aggregate measurements under CC BY-NC 4.0.
