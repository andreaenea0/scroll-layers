# From one ink candidate to an editable surface

A high 3D score tells you where to inspect a scan. To follow the nearby papyrus, choose a point on the correct sheet in XY or pass a peak from [Ink Cube](ink-cube.md) directly. **Ink Trace** fits a local TIFXYZ to the raw CT. No surface prediction, scroll axis, reader weights or other marks are needed for tracing.

The optional [profile alignment](ink-register-results.md) helped 9B and lost on the two transfer panels pooled. Use the original trace below for a new scan.

```sh
# After generating the PHerc. 841 review in the Ink Cube example
python3 -m recto.winding.ink_trace review candidate.tifxyz --peak 1 --volume-id 20250821151531

# Or start at an XYZ voxel in your own local scan
python3 -m recto.winding.ink_trace scan.zarr patch.tifxyz --xyz 3584 4160 14336
```

[Implementation](ink_trace.py) · [Evaluation](ink_trace_test.py) · [Results on 55 crops](ink-trace-results.md) · [Data and credits](../../DATA_SOURCES.md)

Use NumPy, SciPy, tifffile and Zarr 3 from the [requirements](ink-requirements.txt). The second command illustrates the center of the example context. Choose your own point on material in the CT. Pass a uint8 ZYX array as a NumPy file or Zarr, or a Zarr group with array `0`. Use a new output directory. A full scan supplies a 256³ crop around the point, shifted inward when near a boundary. With a single NumPy crop the origin is zero.

In a review folder, coordinates and exported meshes refer to the **original scan**, including its offset. Use the same volume in VC3D. A rank from `peaks.csv` is one-based. The first PHerc. 841 candidate produced 14,483 vertices and 14,205 complete quads in 2.63 seconds including writing and reading the TIFXYZ on a CPU. Maximum coordinate difference after a float32 round trip was 0.00049 voxel. The candidate can land between layers. Inspect its XY intersections before extending it. If necessary use `--xyz` in the same review to choose a better point.

## Why use a separate depth field?

A field that helps an ink reader pool nearby signals can follow small ridges across the width of one sheet. For tracing we estimate normals over a wider neighborhood, with 1.65-voxel initial smoothing and a 14-voxel tensor scale. Integrate their directions in a cosine basis with free boundaries. Alternate integration and a bounded change of layer spacing ten times. Take the level at the seed, offset it through that point and keep only the connected faces there, at a grid pitch of two voxels. This assumes one locally single-valued sheet. It can fail where several sheets touch, where a sharp bend turns back, or where the CT shows little structure.

## Fixed transfer check

The PHerc. 841 w00 set of 16 crops was used for development, including several integration scales, local flow and a CT ridge correction. The other four sets were used in earlier ink tests. We saw their counts and coordinates. We fix the trace and the following comparison before measuring its errors on these sets.

1. Enumerate the 192-stride crops containing [PHerc. 841](ink-841.md) or [PHerc. 1447](ink-1447.md) benchmark positions. Choose the labelled ink point nearest the crop center within 85 voxels. Consider only coordinates between 12 and 243 on all axes. Test the other reference points 24 to 112 voxels from this seed, requiring at least 16 positive and 32 negative labels in that annulus. This gives **55 further crops, 45,964 comparisons**, including 21,139 ink positions. Neither the labels nor any reference surface enters the tracer. The evaluator supplies one point known to lie on that reference. This tests tracing given a click. It does not test the automatic choice of the peak.
2. On the same chart, compare with a plane through the seed and the original **fine** Ink Cube level through the seed. Measure the Euclidean distance to each mesh along lines parallel to the common chart depth direction using bilinear interpolation. Keep missing intersections in the denominator as misses. Count support, hits within two or four voxels and distances over eight and sixteen.
3. **Primary check.** With the exact seed, require more hits within two and fewer distances over eight plus missing positions than the fine field on the combined transfer set. Report every segment, including misses, and the ink and blank subsets. Repeat with the seed moved four voxels along each sign of its reference normal, keeping the evaluation targets fixed.
4. The two PHerc. 841 sets contain 11 and 3 crops. The PHerc. 1447 sets contain 21 and 20. Crops overlap. Scores measure proximity to published geometry, which can be wrong, as [Villa #3076](https://github.com/ScrollPrize/villa/issues/3076) reports for parts of w058. This cannot establish sheet identity.

```sh
python3 -m recto.winding.ink_trace_test cache --fetch
```

Use the [Ink Cube setup](ink-cube.md#quick-check-on-pherc-841) for the benchmark dependencies. No checkpoint is used. Each output list gives total, supported, within two, within four, over eight and over sixteen, in that order. Index 0 is development. Use `--case 1 2 58 60` for transfer only.
