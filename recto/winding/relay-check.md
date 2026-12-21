# A review point for a four-mark trace

[Relay](relay.md) advances the original guide through overlapping CT windows. **It can get onto the wrong sheet and continue smoothly.** Looking only for abrupt jumps misses these errors. The reverse side of each new window contains a second estimate of an already traced area. A disagreement there, together with a nearby competing surface, is a reason to check what followed.

```sh
python3 -m recto.winding.relay_check scan.zarr guide.json trace64
```

[Use the pinned Scroll Trace setup](relay.md#run). The input can also be a local uint8 ZYX NumPy cube with `--origin X Y Z`. Choose a new output directory. This version traces at half-width 64 and uses the same five calls and surface as the standard Relay command. It adds three files to the TIFXYZ.

| File | How to use it |
|---|---|
| `review.json` | Import as a VC3D point collection on the source volume. Inspect the orange point and follow the CT back toward the marked row. |
| `priority.json` | Sort multiple traces by descending `review_score`. It also records the chosen row, column and XYZ. |
| `risk.tif` | Float32 ranking map in the TIFXYZ grid, higher for vertices to review first. Unsupported cells have value −1. |

Every complete trace has a suggested point even if nothing is wrong. Scores are relative. A smooth common mistake can evade both windows. The tool leaves every mesh vertex in place. Check the original CT before accepting or extending it.

[**Transfer results on all 1,192 guides**](relay-check-results.md) · [Per-region counts](relay-check.csv)

## Method

The [observer](relay_check.py) saves all five predictions in common depth coordinates. Each ray gets the maximum distance between the retained height and any overlapping prediction. Preserve the network's probabilities for a neighboring sheet at the proposed depth, within two and within six voxels, and for a second plausible target peak at least five voxels away. Multiply the smoothed disagreement and competition terms. Carry their running maximum outward, with a small lateral Gaussian diffusion at each step. Weight by distance from the guide and the local support for both identities.

The RMS of the final risk map ranks entire traces. To choose the point within a trace, multiply each vertex score by 0.5 plus the square root of the largest incident step in depth and take the supported maximum. These choices were made after exploring many combinations on the three development regions and the 13 regions in [the first test](relay-results.md). There were no extra fitted weights.

## Transfer test fixed before scoring the 19 regions

[Evaluation code](relay_check_test.py) · [Radmehr Vafadar's Spatial v5 validation panel](https://github.com/RadmehrVafadar/scroll-trace/blob/38d6f8e437cdcd8978516e0b15588d3759ad276e/docs/surface-spatial-validation.json)

Use **every** validation region outside the Z origin 10192 used for the first 13-region test. That leaves 19 regions and 1,192 guides at eight other Z origins in Scroll 1. They were used by the upstream author to select v5. We saw their published short-range counts. Their long-range predictions and markers have not been used for our method selection. The original 24-voxel reach should reproduce 775,608 target hits and 4,564 other hits among 799,812 eligible rays, with 163 traces hitting another ID.

- **Main test.** Sort the 64-voxel traces by review score. Inspect the first 20%, rounding to the nearest whole trace. Count how many contain any eligible hit on a different nonzero label and how many such hits those traces contain. Compare with ranking by largest absolute offset step in the same trace. Require increases on both counts. Also report the ranking by maximum local foreign probability at the chosen depth.
- **Localization.** Give each method one marker per trace. The two controls use their largest incident offset step or largest local foreign probability. Check if a labelled error is exactly there, within four or eight grid steps in Euclidean row-column distance or within eight 3D voxels. Grid distances refer to a chart at two-voxel pitch. Report on the selected 20% and on every trace.
- **Vertex budget.** Across all unmarked vertices, compare the top 1%, 5% and 10% by downstream risk, step size and local foreign probability. Include unlabelled vertices in the budget. Count hits on the target and other IDs using the same fixed eligibility as before. No vertices are actually removed.
- **Tracing transfer.** Repeat the original outer-band and full half-width 64 tests against a single wide v5 call. Include target, other, unlabelled and outside counts. All comparisons use the same guides and rays. The metrics reflect the supplied instance labels. They cannot establish actual human review time saved.

```sh
python3 -m recto.winding.relay_check_test local-cache
```

Add `--temporary` to hold just one pair of source files on disk at a time, `--offline` to reuse a complete local cache or `--region 0` for the first cube in sorted order. The public runner prints region summaries and pooled scores. We also run regions in separate local processes and pool their arrays in sorted order. Ties in scores keep the original enumeration order.

## Data

Data used in the preparation of this comparison were obtained from the **EduceLab-Scrolls** dataset. Parsons, S., Parker, C. S., Chapman, C., Hayashida, M., & Seales, W. B. (2023). *EduceLab-Scrolls: Verifiable Recovery of Text from Herculaneum Papyri using X-ray CT.* ArXiv [Cs.CV]. [doi:10.48550/arXiv.2304.02084](https://doi.org/10.48550/arXiv.2304.02084). Credit the Vesuvius Challenge for the Scroll 1 volumetric instance labels and the Scroll Trace author for the fixed regions and scoring protocol. Follow the [data terms](https://dl.ash2txt.org/LICENSE.txt) before fetching. All CT, masks and individual scan-derived paths stay local.
