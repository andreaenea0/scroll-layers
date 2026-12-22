# Follow a marked point by aligning neighboring CT profiles

**[Transfer results](ink-register-results.md)** · The original trace is the default. Alignment lost on the two transfer panels pooled at two and four voxels.

**Input** is a uint8 scan and one XYZ mark on a sheet. **Output** is an editable [TIFXYZ grid](ink-trace.md) with the mark fixed. No weights, labels or supplied direction are needed. To try it from the repo root, use a full-resolution scan on disk, an unused output path and your point in native XYZ voxels.

```sh
python3 -m recto.winding.ink_trace scan.zarr proposal.tifxyz --xyz "$x" "$y" "$z" --align
python3 -m unittest recto.winding.test_ink_register
```

With a saved Ink Cube review, use `review proposal.tifxyz --peak 1 --align` in place of the two paths and XYZ arguments. Leave off `--align` for the original surface. Check both in the scan. A fixed mark does not ensure the other side of a contact lies on the same sheet.

## What changes

The [point trace](ink_trace.py) finds a sheet by integrating estimated normals. A small slope error can accumulate as the trace grows away from the mark. The [additional step](ink_register.py) looks for agreement in the **sequence of CT intensities through the material**. This can follow a shared feature without designating the brightest point on every line as the writing face.

Every four chart pixels, sample depths −25 through +25 voxels around the proposed surface. Smooth the stacks separately across the chart and through depth. For each adjacent pair estimate the relative displacement by linearizing the difference between the two profiles, weighted toward the current face. Give less weight to poorly explained differences. Fit all displacements jointly by sparse least squares with a squared graph Laplacian penalty. Recenter at the mark and repeat four times. Limit the final correction to 24 voxels, keep the same set of faces and keep the four vertices around the mark fixed. The bound on a depth change across an edge is the larger of 3.2 voxels and its original absolute change. An already steep edge may remain steep.

## Test fixed before scoring the two transfer panels

The [HTC682 panels](ink-panels.md) have already been used for ink experiments. These are **known patches**. We developed the alignment on the five PHerc. 9B interiors, testing profile matching, smoothing, regularization and iteration counts. This comparison checks transfer to PHerc. 500P2 and 841 using one frozen setting. It does not estimate whole-scroll reliability or measure how well a human can place a mark.

* Use the same [non-overlapping 192³ evaluation interiors](ink_first.py) with at least 1,024 known cells. A raw crop is 256³ voxels, so neighbors share context. Supply only the reference XYZ nearest each crop center, without a tangent or direction. Score all known positions from 24 to 112 voxels (inclusive, Euclidean) from that mark. There are 19 transfer crops on 500P2 and 12 on 841.
* Compare a plane in the inferred chart, the original fine field, the slower-varying field used in Ink Trace and that same trace with alignment. Intersect the reference position's chart depth line with the bilinear mesh. Count distances ≤2, ≤4 and ≤8 native voxels. Missing intersections count as misses. Also count hits among positive labels, complete quads and edges over four voxels. Positive labels include pseudo-labels.
* The primary check is **more hits at both two and four voxels** on the pooled transfer set compared with the current Ink Trace. Report both panels separately, including losses, the number of crops improving at two voxels and the separate development result. Keep the vertex mask fixed. This is a geometry test with an exact mark. It measures neither sheet identity across a fold nor recognition of text.

On 9B the original trace reached 17,023 of 50,185 positions within two voxels. Alignment reached 25,072. Limiting the final displacement removed 543 edges longer than four voxels in the unconstrained version without changing that hit count.

## Reproduce

Use the [panel setup](ink-panels.md) with a new JSON file for each run. This geometry comparison does not call either neural network. Use `--offline cache` for cached input. The output contains counts and elapsed times, with no scan pixels or grids.

```sh
python3 -m recto.winding.ink_register_test development.json --fetch cache --only PHerc0009B
python3 -m recto.winding.ink_register_test transfer.json --fetch cache --only PHerc0500P2 PHerc0841
```

## Credits

Credit to [Angelotti et al. and the Vesuvius Challenge](https://scrollprize.org/data#how-to-cite), the CT, surface and annotation contributors and [HTC682](https://github.com/HTC682/ink-in-3d/tree/e6c80d47f83d19d056ad8aad7da31a146c3afa03) for the evaluation panels. Public scan data and derived measurements are [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). New code is MIT. See [data sources](../../DATA_SOURCES.md).
