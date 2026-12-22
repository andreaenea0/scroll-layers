# PHerc. 841 with the same Reader V3 checkpoint as ink3d

**Ink Cube scores 0.85371 centered AUC with the original Reader V3.** [ViewsEngineer’s ink3d](https://github.com/yuichi916/vesuvius-ink3d/blob/770107e72c785aa202f92a31e0ed4d9a7c7f85fc/RESULTS.md#L3-L23) reports 0.8257 with its submitted 256³ default and up to 0.8285 for its archived 224³ runs. This clears the [predeclared comparison](https://github.com/andreaenea0/scroll-layers/blob/ce0c0814f5941371509c098e84da9a3cffc70d20/recto/winding/ink-depth-v3.md) by 0.0280 and 0.0252 respectively. **This is a comparison across reports.** We did not rerun ink3d. The [external CSV](https://github.com/yuichi916/vesuvius-ink3d/blob/770107e72c785aa202f92a31e0ed4d9a7c7f85fc/results/default_v3_256.csv) matches our mesh and ink counts but supplies no coordinate hashes.

[Repeat the run](ink-depth-v3.md#reproduce) · [Reader V3 scores and coordinate hashes](ink-depth-v3.json) · [Extra summaries](ink-depth-v3-extra.json) · [Argus run and other models](ink-depth-results.md)

## Replacing just the checkpoint

We repeated [the original test](ink-depth.md) with Domenico Russo’s Reader V3 in the same axis-free Ink Cube code. The evaluator's coordinate and index/label hashes match between the Argus and Reader V3 runs for all three meshes. Both used the same 171 overlapping CT crops, 256³ native voxels each. The new run used 3,860 directional reader calls and about 3,577 seconds of elapsed time on CPU for prediction under concurrent workloads. The 60,213 positions have 16,041 positives. Each is sampled at 27 depths.

**The V3 substitution lowers centered AUC by 0.00353 and four-step pair ranking by 1.61 percentage points.** All three meshes show a decline on both measures. At 32 steps V3 just edges ahead on average. For both readers, each mesh is weighted equally.

| Pipeline | Band | AUC | 4 steps | 8 | 16 | 32 |
|---|---|---:|---:|---:|---:|---:|
| Ink Cube · Reader V3 | point | 0.85867 | 0.79783 | 0.80739 | 0.81018 | 0.86984 |
| Ink Cube · Reader V3 | center | 0.85371 | 0.79875 | 0.81709 | 0.82454 | 0.86570 |
| Ink Cube · Reader V3 | minus | 0.74384 | 0.69143 | 0.69804 | 0.71122 | 0.74645 |
| Ink Cube · Reader V3 | plus | 0.77330 | 0.73544 | 0.75292 | 0.76828 | 0.79238 |
| Ink Cube · Argus v3 | point | 0.86241 | 0.80728 | 0.81744 | 0.82659 | 0.87158 |
| Ink Cube · Argus v3 | center | 0.85724 | 0.81482 | 0.83267 | 0.83631 | 0.86488 |
| Ink Cube · Argus v3 | minus | 0.72466 | 0.70250 | 0.71501 | 0.70909 | 0.72162 |
| Ink Cube · Argus v3 | plus | 0.78507 | 0.73460 | 0.75079 | 0.76309 | 0.79541 |

Point samples the marked location. Center takes the maximum of the nine scores at offsets −4 through +4. Minus and plus do the same after moving the band nine voxels in either direction. A four-step pair separates points by about 0.19 mm in the mesh chart. Pair ordering awards half credit for ties.

| Mesh | Sites | Ink | Center V3 | Center Argus | 4 steps V3 | 4 steps Argus |
|---|---:|---:|---:|---:|---:|---:|
| w00 | 30,905 | 7,432 | 0.86315 | 0.87035 | 0.79148 | 0.81172 |
| …52896 | 18,750 | 6,114 | 0.88011 | 0.88208 | 0.86306 | 0.86798 |
| …52405 | 10,558 | 2,495 | 0.81787 | 0.81930 | 0.74170 | 0.76477 |

## Other depth summaries

Each entry gives **ink3d default / Ink Cube**, both with Reader V3. On w00, ink3d leads on all four means. Ink Cube leads on the other two meshes. The largest gains are concentrated on the smallest mesh. These scores remain sensitive to normalization, support weighting, projection, tiling and quantization. The original maximum ±4 is the main endpoint.

| Summary | w00 | …52896 | …52405 | Mean |
|---|---:|---:|---:|---:|
| Peak ±2 | 0.87050 / 0.87135 | 0.87036 / 0.88432 | 0.75202 / 0.82190 | 0.83096 / 0.85919 |
| Mean ±2 | 0.87695 / 0.87168 | 0.87148 / 0.88570 | 0.75340 / 0.82434 | 0.83394 / 0.86057 |
| Mean ±3 | 0.87773 / 0.87234 | 0.87152 / 0.88582 | 0.75376 / 0.82630 | 0.83434 / 0.86148 |
| Mean ±4 | 0.87747 / 0.87215 | 0.87075 / 0.88556 | 0.75328 / 0.82767 | 0.83383 / 0.86179 |
| Gaussian σ 2, ±4 | 0.87740 / 0.87210 | 0.87147 / 0.88576 | 0.75356 / 0.82576 | 0.83414 / 0.86120 |

The three meshes overlap on one previously studied patch. The labels can include model assistance. Neither the absolute scores nor differences establish readable letters. [Original protocol, credits and limitations](ink-depth-results.md#what-was-measured) · [Data terms](../../DATA_SOURCES.md). Measurements CC BY-NC 4.0.
