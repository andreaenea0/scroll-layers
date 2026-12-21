# Can three surfaces recover the marked sheet on PHerc. 139?

We use the [CubeInk v3](https://github.com/karansaptarshi/cubeink/tree/ab629a567743fe80ced87f3bcfb4997a773bdab8) test beds by [karansaptarshi](https://github.com/karansaptarshi) and contributors. The authors chose the cuts and fixed the input hashes. We know the counts and their published results. PHerc. 139 has featured in earlier work on mesh recovery and ink. The data are public and could have entered reader development. This test extends the [fixed Ink Hunt method](https://github.com/andreaenea0/scroll-layers/blob/db0900809252c6aac8c1b77dea4b588fc65c8d2e/recto/winding/ink-hunt.md) to a different benchmark and scroll. We set these checks before scoring.

## Inputs and comparison

- [Frozen](https://github.com/karansaptarshi/cubeink/blob/ab629a567743fe80ced87f3bcfb4997a773bdab8/frozen.json) gives **12 non-overlapping 256³ CT crops** at 9.362 µm, acquisition 20250728140407. The 169,816 supervised positions include 121,303 with ink and 48,513 without. There are three crops each on w039, w040, w041 and w044. They are centered on the target geometry and selected for ink. A simple center prior can be strong.
- [Layers](https://github.com/karansaptarshi/cubeink/blob/ab629a567743fe80ced87f3bcfb4997a773bdab8/layers.json) gives **four tiles in three further contexts**, including a repeated context and partial overlap. The 9,536 paired positions are 9 to 25 voxels apart. Every marked endpoint is on w040 and the other is on w041. A win here establishes no reverse-direction result.
- Verify every array with a supplied digest. Give the predictor only the raw CT. Use the same frozen Argus v3 checkpoint in axis-free mode. Fix selections before consulting the reference positions. Geometry, normals and labels are for evaluation only.

## Sheet retrieval

1. **Primary.** For each of the 12 cubes count the fraction of labelled ink positions within four voxels of any of the first three proposed surfaces. Average the fractions equally across cubes. Compare Vote with Center, Peak and Weighted from the [55-crop test](ink-hunt.md#fixed-transfer-test). Success requires beating **all three**. The highest single-grid hit rate can be reported separately as a retrospective measure. Report misses and limits even if a control wins.
2. Count a point at most once using the chart intersections from [Ink Trace](ink-trace.md#fixed-transfer-check). Give a missing proposal zero coverage. Also report two and eight voxels, first proposal only, blank coverage and total grid cells. A surface passing through unmarked material on the right sheet can be correct.
3. For each of the 9,536 pairs compare the **first rank** from one to three whose surface comes within four voxels of the marked and of the blank endpoint. Unreached equals rank four. Report marked first, blank first, tied hit and neither. Compare the same four methods. This tests where a reviewer lands. It is separate from the detector's ranking at two known locations.

## Ink at known locations

Independently of proposal selection, use trilinear interpolation of the native [Ink Cube](ink-cube.md) scores. Compare the [published CubeInk v2 and v3 tables](https://github.com/karansaptarshi/cubeink/tree/ab629a567743fe80ced87f3bcfb4997a773bdab8/scores) on the same input hashes. Use maximum within ±4 as in their evaluation, with midrank AUC and tied-score average precision. Also report the center, mean within ±3, mean of the two ±12 offsets and raw CT control. Use equal weight across cubes and count which endpoint ranks higher for each of the paired positions. Different readers and different ways to construct surfaces prevent attributing a difference to the charts alone.

The [open CT data](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/LICENSE.txt) and Scroll Prize [ink labels](https://huggingface.co/buckets/scrollprize/datasets/tree/ink_9um/labels/native9-scrollprizeorg-21slices) are used for challenge research. See [data credits and terms](../../DATA_SOURCES.md). This comparison shares aggregate metrics, code and reproduction steps only.
