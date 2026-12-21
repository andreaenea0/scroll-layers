# Where the public traces diverge on PHerc. 139

[Results from both CT acquisitions and a paired VC3D review list](split-check-results.md)

[mrluker’s report in Villa #3076](https://github.com/ScrollPrize/villa/issues/3076) identifies one block where the w046 trace separates from w045. Does the [earlier proposal between w045 and w047](README.md) pick up the same material there? We had already used this interval for development and measured [raw CT evidence on a different set of rays](fine.md). This is a local follow-up to the reported problem. No global ground truth is implied.

## Geometry already measured

Start at each valid vertex of the [registered w046](inputs.json) and intersect its local normal line with w045, w047 and the [existing proposal](https://github.com/andreaenea0/scroll-layers/blob/57d340d8aa205a00ff5055233a5358033201f1a2/recto/winding/ph139-45-47-review.zip). Use the same [local intersection procedure](solver.py) throughout. The proposal used w045, w047 and the public M7 prediction, without w046 coordinates. Geometry agreement measures proximity to w046. We do not know which trace should prevail where they differ.

| Selection | Rays | Proposal present | Proposal within 2 | Within 4 | Midpoint within 2 |
|---|---:|---:|---:|---:|---:|
| w045 within 4 voxels | 87,225 | 75,315 | 108 | 272 | 486 |
| w045 farther than 4 and Z in 4197–6335 | 15,798 | 14,848 | 7,526 | 9,297 | 3,395 |
| Previous row with w045 below −4 and w047 above +4 | 15,160 | 14,415 | 7,521 | 9,280 | 3,387 |

Of 104,361 w046 vertices, 103,037 had a w045 intersection. Distance is in native voxels measured along the local w046 normal. The midpoint is halfway between w045 and w047 intersections. Absent intersections count as misses.

## Two CT acquisitions

We fixed the following comparison after seeing the geometry table and before computing the local CT support counts. Use the last row, require a span of at most 80 voxels, and require the proposal to lie strictly more than four voxels from each end inside that span. Keep only complete in-bounds raw profiles with positive interpolated values between the two intersections. Include profiles without qualifying peaks.

- **Main comparison.** On rays where the proposal and w046 are more than eight native voxels apart, count a peak within four of w046 alone, the proposal alone, both or neither. A single peak cannot support both there. Report the other separations (up to two, over two through eight) and midpoint counts too.
- **Data.** Sample every half voxel from w045 toward w047. Use the [20250728140407](inputs.json) native 9.362 µm CT and the separate [20260413113053](fine.py) 1.129 µm CT at level 2, using its published affine. Restrict each acquisition separately, then tabulate joint outcomes on rays valid in both. The affine can have local residual errors of several voxels.
- **Signal.** Apply the [same separated peak test](fine.py) in each scan. Smooth at σ = 0.65 native voxels. Require an interior maximum of at least 90, clearance of six voxels from each flank and a low run at least 1.5 voxels wide on both sides. Use a cutoff of 65 and repeat at 50 and 80. The intensity scales can differ. This proxy can miss real material in contacts or count multiple bands within a sheet. The same test can also favor a candidate farther from the flanks.

## Run

```sh
python3 -m recto.winding.split_check cache --fetch --source geometry
python3 -m recto.winding.split_check cache --fetch
```

[Source](split_check.py) · [Scan attribution, licenses and transforms](../../DATA_SOURCES.md)

Use `--source native` or `--source fine` for one scan. The full comparison requests approximately 5.8 GB of byte ranges from raw 128³ uint8 blocks. Profile contributions are cached separately. Rerun after interruption, omit `--fetch` to require cached data. The `native_by_fine` table has native outcomes as rows, fine outcomes as columns, each ordered neither, w046 alone, proposal alone, both. The archive is verified against SHA-256 `d4fafa3730eab973e2000f5fc8457e210d4ac6eee776d8a1472095e483d8a4e4`.
