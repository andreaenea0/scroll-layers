# A second mark where the traces disagree

**The suggested inspection point met [both predeclared criteria](https://github.com/andreaenea0/scroll-layers/blob/0c679a99e224c8d8d5cb659c8233bffc9ca3b06d/recto/winding/ink-steer.md#comparison).** With a simulated second click, coverage within four voxels rose from 73.59% to 82.55%. The same correction at a random candidate reached 76.89%. Using a second mark helped most in a few badly drifting crops. It could also make a good surface worse.

[Try it in VC3D](#try-it-in-vc3d) · [Method](ink-steer.md) · [Per-crop results and CT hashes](ink-steer-results.json) · [Scoring code](steer_score.py)

## On 36 native CT crops

Each method receives a correct first point. Only the two correction methods may request a second. If the simulated operator could not provide it or the fit rejected it, the score includes the original grid. The random column averages every feasible choice in each crop, including failed attempts. We evaluated 1,096 possible requests to measure the expected result of **one** random request.

| PHerc. | Crops | Guided corrections applied | Within 4, first | Random | Guided | Over 8 or missing, first | Random | Guided |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 9B | 5 | 2 | 63.85% | 70.60% | 77.46% | 12.00% | 8.99% | 7.55% |
| 500P2 | 19 | 8 | 66.19% | 70.86% | 75.63% | 12.94% | 9.32% | 6.30% |
| 841 | 12 | 8 | 90.74% | 89.19% | 94.55% | 1.13% | 1.08% | 0.21% |
| Equal-scroll mean | 36 total | 18 total | 73.59% | 76.89% | **82.55%** | 8.69% | 6.46% | **4.69%** |

**Where it helped.** The count within four voxels rose in 9 crops, stayed unchanged in 22 and fell in 5. On 500P2 crop 12 it rose by 15,016 sites. On crop 28 it fell by 1,229. One crop had no feasible target. The remaining 17 unused attempts lacked an accepted reference mark. Random selection applied an expected 21.85 corrections over these 36 crops. All three methods had full geometric support.

**Where to be careful.** On 841, the suggested mark improved geometry overall but lost 797 ink sites within four voxels relative to the original. The procedure requires a person to recognize the same face in CT. Our test simulates ideal responses on a known surface. We have no measure of human time or error. These crops have been used for earlier development, and neighboring CT contexts can overlap.

| All 522,481 positions pooled | First mark | Random expectation | Guided |
|---|---:|---:|---:|
| Within 2 voxels | 251,431 | 268,735.9 | 282,217 |
| Within 4 voxels | 386,577 | 401,515.0 | 428,626 |
| Over 8 or missing | 46,821 | 34,386.2 | 23,196 |
| Over 16 or missing | 1,283 | 1,668.2 | 743 |
| Ink sites within 4 of 135,310 | 98,005 | 100,885.0 | 106,167 |

[Paired bootstrap](steer_interval.py), added after scoring. Resample whole crops with replacement within each scroll, then average the three scroll rates equally. Over 10,000 draws the 95% intervals for the change in coverage in percentage points are +2.67 to +16.25 against the first mark and +1.04 to +12.04 against random. For severe errors they are −8.73 to −0.57 and −5.68 to +0.40, respectively. The second interval includes zero. These describe variation over the sampled crops, with only five crops on 9B. They do not predict variation on new scrolls.

Run the [comparison commands](ink-steer.md#reproduce) to regenerate the JSON. The fields `one`, `guide` and `random` are ordered as in the table above plus the supported count. For all six fields, the `equal_scroll` array uses total positions as denominator in each scroll. Divide the fifth count by the positive count for ink-only coverage.

```sh
python3 -m recto.winding.steer_interval recto/winding/ink-steer-results.json
```

## Does the choice of location matter?

These [follow-up controls](steer_control.py) use the same 36 development crops and the same budget. Each run reproduced all 36 original CT hashes and the exact first-mark and guided counts. [Per-crop data](ink-steer-control.json) give the counts within four, over eight or missing, and ink within four, in this order.

Remove both trace-disagreement terms from the kernel when selecting the request, when applying the correction, or both. The remaining spatial term still accounts for the first mark and where the surrounding surface has valid support. All unavailable attempts count. No available answers failed the fit.

| Disagreement used for | JSON key | Applied | Within 4 | Over 8 or missing | Ink within 4, pooled |
|---|---|---:|---:|---:|---:|
| Neither | `both_zero` | 15 | 76.07% | 6.92% | 105,508 |
| Correction alone | `position_only` | 15 | 76.40% | 6.28% | 106,373 |
| Request alone | `correction_only` | 18 | 80.66% | 5.40% | 100,726 |
| Both | `original` | 18 | **82.55%** | **4.69%** | 106,167 |

The two policies asked at the same location in seven crops. The largest geometry gain came from choosing the request. Part of that gain can come from finding more answerable locations. The full method covered 206 fewer ink sites than the correction-alone control.

**Spatial checks.** Requiring a path of known reference sites in the crop from the first mark to the answer left all 18 accepted answers and the counts unchanged. A step must join four-neighbors on the reference image and span at most six native voxels. This checks local annotation connectivity. Touching sheets can still be ambiguous. Restricting scores to sites at least 32 native voxels from the seed and from the requested answer where available left 408,748 positions. Within four voxels, coverage rose from 69.82% to 78.32% with guidance. The pooled gain was 30,391 sites. Over eight or missing fell from 9.31% to 5.89%.

**How accurate must the second mark be?** Shift every available answer along its crop's fixed camera depth axis. Leave the first mark unchanged. All 18 answers still passed the geometric checks at each shift. Percentages average the three scrolls equally.

| Shift, native voxels | Within 4 | Over 8 or missing | Ink within 4, pooled |
|---|---:|---:|---:|
| −4 | 76.11% | 4.90% | 98,532 |
| −2 | 81.52% | 4.71% | 106,556 |
| 0 | 82.55% | 4.69% | 106,167 |
| +2 | 78.44% | 4.73% | 98,773 |
| +4 | 73.14% | 5.01% | 88,726 |

At +4 the within-four rate fell below the first mark alone. A displaced answer can still reduce large errors while moving much of a good surface out of tolerance. Inspect the depth of the confirmed point carefully. The sign of this simulated shift refers to each camera's coordinate system.

Run after the [main comparison](ink-steer.md#reproduce). The command writes one JSON record per line.

```sh
python3 -m recto.winding.steer_control cache > controls.jsonl
```

## Try it in VC3D

Use a completed [Ink Focus search](ink-focus.md#try-pherc-841) as input. On the first run, check that the starting point belongs to the intended face. Use `--xyz X Y Z` to pick it yourself, or `--rank 1` to use the first proposal's seed. These commands do not call the reader again.

```sh
python3 -m recto.winding.steer_focus search-v3 inspect --rank 1
python3 -m recto.winding.ink_focus_view inspect inspect-project --appimage "$app"
```

VC3D opens at the suggested **inspection** location on the original proposal. The first point in the collection is your seed. The second is a request. Follow the first face in adjacent slices, move the Focus to the correct depth near the request and copy its native XYZ coordinates. If you lose the face, keep the first grid for review. Do not copy the suggestion as a correction.

After identifying a second point, repeat with the original input and starting mark. Supply three numbers in place of `X Y Z`.

```sh
python3 -m recto.winding.steer_focus search-v3 corrected --rank 1 --confirm X Y Z
python3 -m recto.winding.ink_focus_view corrected corrected-project --appimage "$app"
```

The corrected grid is in `corrected/surfaces/rank-01.tifxyz`. The two marks are in `review.json`. Both output folders include independent copies of the local CT and overlay. The original search stays unchanged. Use separate, new output folders. For a standard Linux executable, use `--vc3d` instead of `--appimage` in the viewer command.

**Software check.** On the [841 Reader V3 example](ink-focus.md#try-pherc-841), we entered a deliberately displaced second point to test the edit. The surface moved 2.91 voxels in depth there. After float32 export both marks were within 0.00005 voxel in depth. VC3D adbc99a imported the two points and all 20,815 valid vertices, showed intersections in three views and re-exported the identical coordinates and missing positions. Reopening moved the Focus by less than 0.001 voxel. This does not certify the displaced point as a correct annotation.

Credit HTC682, Angelotti et al., the Vesuvius Challenge, Villa and the source teams listed under [data sources](../../DATA_SOURCES.md). Measurements CC BY-NC 4.0, original code MIT.
