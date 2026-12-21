# Search a region of a local CT

[Ink Cube](ink-cube.md) can write scores directly into the coordinate frame of a full scan. Choose a box, including boxes crossing crop boundaries. The result is a separate **VC3D overlay**. The box can cover many sheets. Each score is evidence for review and may respond to a nearby surface.

## On your scan

[Install the CPU reader](ink-cube.md#quick-check-on-pherc-841). Use a local uint8 ZYX array with each side at least 256 voxels. Input can be a memory-mapped NumPy file, a Zarr array or a group with level `0`. Use a losslessly populated source. Absent chunks in a sparse array can be indistinguishable from measured zeros. Choose a **new output path** outside the source.

```sh
python3 -m recto.winding.ink_region scan.zarr region.zarr \
    --origin 14285 4110 3536 --size 96 96 272 --axis-free --plan
python3 -m recto.winding.ink_region scan.zarr region.zarr \
    --origin 14285 4110 3536 --size 96 96 272 --axis-free \
    --weights cache/argus-v3.pth --cache work/region
```

- Supply the first voxel in **Z Y X** and the extent in **depth height width**. The example uses PHerc. 841, scan 20250821151531. Adjust both triples for other volumes.
- `--plan` reports the number of 256³ contexts and the bytes of temporary float scores. Allow more space for the output and file headers. Use `--fetch-weights` once if you need the [pinned checkpoint](ink_argus.py).
- `--axis-free` evaluates both orientations. For the faster oriented mode replace it with `--umbilicus path.json`. Use the same native coordinate frame, with `points_zyx` ordered by increasing Z. The axis from the PHerc. 841 benchmark is `cache/benchmark841/PHerc0841__20250821151531.json`.
- `--cache` keeps a private copy of partial score tiles to resume a large job. A cache hit requires identical CT bytes, box intersection, tile start and axis input. Without it, scratch files live in a temporary directory. Store the cache outside the scan and keep the result private until reviewed.
- [Attach the output in VC3D](ink-cube.md#show-the-score-over-the-original-ct-in-vc3d) with the matching CT as the active volume. For this example enter **3672, 4158, 14333** in **XYZ** Focus. Select the score as the overlay, choose intensity as alpha and use a window of 1–255. Zero means unmeasured, 1–255 encodes a score of (byte − 1)/254. The single-level Zarr uses native array indices. It carries no physical scale. Use the original CT for measurements.

## What runs

[Source](ink_region.py) · [Grid, blending, resume and input-change tests](test_ink_region.py)

Use the [evaluation grid](ink_tiles.py) of 256³ crops, anchored at zero with stride 192. At a high scan edge that falls between grid positions, add one final full crop flush with the edge. For each crop keep the full CT context but evaluate only leaves needed by the requested voxels. Weight scores by the product of three tent functions floored at 0.001. Combine in float64 **before** quantizing. Write each touched 64³ chunk once and leave everything else as fill. CPU costs grow with the number of crops and leaves, even for narrow regions.

## Real scan check

The example box spans two crops beginning at (14208, 4032, 3456) and (14208, 4032, 3648). We used the oriented mode on an array populated with the two complete public CT crops, preserving native indices. With two PyTorch threads the 95 reader calls and assembly took 119 seconds after loading weights. Repeating with the same cache used zero reader calls. This measurement is for one region on one CPU.

1. Independently run [the benchmark evaluator](ink_tiles.py) on the Cartesian product of 15 evenly spaced, rounded voxel indices per dimension from the first to the last included voxel. Include six additional X positions 3647, 3648, 3649, 3710, 3711 and 3712. All **4,500** predictions, including **1,575** inside the overlap, gave the same display bytes. The largest absolute score difference after decoding was 0.001969 or less.
2. Recompute the blend from the two cached score tiles using the benchmark's pointwise weights. All **2,506,752** output bytes matched. All values in a 32-voxel margin outside the box were zero.
3. Render the overlay with [Volume Cartographer](ink_overlay_check.py), with plane origin (14205, 4030, 3544). Compare 288 × 288 pixels starting at Y = 4014 and X = 3528 on 11 XY planes at Z = 14333 ± multiples of 29, through ±145. The official renderer reproduced **912,384 of 912,384** array values. Three planes intersected the scored box. The remaining eight checked the empty margin.

These are checks of numerical agreement and placement. See the [CT-only comparison](ink-panels-results.md) and [paired-sheet test](ink-duet-results.md) for predictive performance and failure cases.

[Public data and reader credits](../../DATA_SOURCES.md#ink-from-raw-ct-crops)
