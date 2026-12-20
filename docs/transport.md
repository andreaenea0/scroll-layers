# Follow a surface from 49 landmarks

A reviewer can mark points in rows on a single sheet, ask for a draft, then correct a short list of proposed positions in VC3D. This page covers the initial fit. See [landmark placement](lattice.md) for the coordinate format and [revising a draft](edits.md) for the edit loop. Screen the geometry before using it for any ink work. The method cannot decide which of two adjacent sheets the reviewer intended.

## Try a fixed region

Run these commands from the [installed checkout](../README.md#try-it-on-real-ct) with Zarr support and a new output directory. The supplied [landmarks](../regions/transport-data/marks.json) are subsampled from public surfaces. This example fetches the corresponding CT. It does not need the reference mesh.

```bash
python -m bench.transport_example --case PHercParis4-B1 --support compact \
  --cache cache --fetch --out output/paris
```

Open `output/paris/surface.tifxyz` in acquisition `20260411134726`. Load `output/paris/inspect.json` in the point collection tool. Each marked location needs a human decision. The example uses 16 review points, the uniform selection policy and the compact screen for comparison with the study. Omit `--support compact` to use strict observation checks.

For your own landmark file and local level-zero volume, supply its actual spacing. The values here are for a scan with 8.64 µm voxels.

```bash
scroll-layers draft --fit transport --anchors marks.json --volume scan.zarr \
  --volume-id 20250521135224 --voxel-um 8.64 --policy uniform --budget 16 \
  --support strict --out first-pass
```

A strict screen requires observed native corners at each probe. The compact screen allows certain small enclosed zero clusters under the assumption that the scan clips dark material to zero. Larger missing regions still produce holes. Neither policy can certify the intervening sheet. The masks can exclude landmarks from the exported surface. The original XYZ positions stay fixed in the working grid.

## Spatial test on three scans

After tuning on earlier cases, we froze the [protocol and source digests](../evidence/transport-plan.json), 24 new [regions](../regions/transport-data/sites.json), landmarks and CT samples before fitting any of these regions. This was an internal record. We selected eight regions per scan from nine public segments in total, including eight regions of the same PHercParis4 segment. On the same acquisition each new reference box was separated from the earlier study boxes specified in the protocol and from other new boxes by over 320 voxels on at least one axis. CT blocks may overlap. The test measures spatial transfer on familiar data sources.

Each region contains 72 × 72 reference faces at nominal pitch 20 native voxels. Input consists of a 7 × 7 grid of known positions at stride 12, the scan and its spacing. We retained the full denominator even when the screen returned no faces. A hit means that the reference face center lies within four native voxels of the candidate surface with a normal cosine of at least 0.8. Reverse agreement interchanges the two surfaces. A distant face is a proposal whose center is at least eight native voxels from the reference, regardless of orientation. Four voxels correspond to 31.64 µm on PHerc0172 and about 9.6 µm on the two finer scans.

The planned comparison gained **10,094 reference hits** over a natural cubic surface through the same coordinates, from 65,956 to 76,050 of 124,416. Coverage improved in 19 regions and declined in five. The improvement of 8.11 percentage points includes 28,724 newly covered and 18,630 lost reference faces. Under the same compact screen the comparison favored transport in 21 regions, declined in two and tied in one.

| Acquisition | Cubic | Cubic, compact | Transport, compact | Reverse | Distant / proposed | Improved vs cubic |
|---|---:|---:|---:|---:|---:|---:|
| PHerc0172 | 37.35% | 31.05% | 65.21% | 81.25% | 1,976 / 33,346 | 8 / 8 |
| PHerc1667 | 50.98% | 27.39% | 34.51% | 54.57% | 5,627 / 26,363 | 4 / 8 |
| PHercParis4 | 70.71% | 70.31% | 83.66% | 84.19% | 919 / 41,189 | 7 / 8 |
| All regions | 53.01% | 42.92% | 61.13% | 75.48% | 8,522 / 100,898 | 19 / 24 |

### Where the method fails

PHerc1667-B4 lost 5,125 of 5,184 reference hits. The sampled profiles contain zeros throughout. Neither screened method emitted a face. Interpolation alone reached 98.86% there. B8 on the same scan lost 3,064 hits and B5 lost 1,004. The other losses were PHercParis4-B6 (585) and PHerc1667-B1 (407). **PHerc1667-B7** contains the largest edge-connected group of distant proposals, 450 of its 5,136 exported faces. In that region coverage rose from 50.58% to 63.43% despite the local error. Check both the shape and the supporting CT even in regions with good aggregate results. For instance, the lower XY view of PHerc1667-B1 shows the reference passing through a dark region at the selected display window. Agreement with a reference can reward extrapolation through missing data.

### Observation policy and area

The total reference area is 12.207 cm². Matched area sums the two-triangle areas of covered reference cells. Each connected-area column sums the largest edge-connected matched component in each region. One uses the reference grid, the other uses the proposed grid. These sums describe 24 separate crops. Area places more weight on the coarser PHerc0172 scan.

| Fit and policy | Coverage | Reverse | Distant / proposed | Largest distant group | Matched cm² | Connected reference cm² | Connected proposal cm² |
|---|---:|---:|---:|---:|---:|---:|---:|
| Cubic, all | 53.01% | 53.23% | 29,455 / 124,416 | 1,198 | 4.988 | 3.738 | 3.758 |
| Cubic, strict | 35.67% | 58.47% | 13,425 / 76,122 | 528 | 1.928 | 1.087 | 1.092 |
| Transport, strict | 45.43% | 74.42% | 6,707 / 76,002 | 424 | 3.041 | 2.504 | 2.526 |
| Cubic, compact | 42.92% | 52.95% | 23,137 / 101,215 | 1,153 | 4.102 | 2.731 | 2.735 |
| Transport, compact | 61.13% | 75.48% | 8,522 / 100,898 | 450 | 7.828 | 7.124 | 7.265 |
| Transport, unchecked diagnostic | 74.26% | 74.42% | 12,020 / 124,416 | 510 | 9.693 | 9.534 | 9.580 |

There were zero irregular accepted cells under the [geometric test](../bench/span_score.py). The unchecked diagnostic includes unsupported extrapolation. Never use these working coordinates as a substitute for the masked surface. Median CPU time per region was about 17.7 s for CT sampling, 1.7 s for the solve and 5.84 s for checking both support policies. The median of the per-region sums was 25.36 s. These measurements omit network waiting and the extra screened interpolation controls.

## The first region from each acquisition

The visual examples were chosen by order before scoring. Each figure uses one CT window across all three methods. The center detail uses one pixel per nominal voxel. The bottom two rows show mesh intersections on the same XY sections. A blank in the draft can indicate missing CT or a geometric rejection. The first figure improves coverage by 26.76 points, the second loses 7.85 and the third improves by 16.98.

![PHerc0172-B1. Measured CT along the reference, cubic and transport surfaces and the corresponding XY sections.](../evidence/PHerc0172-B1.png)

![PHerc1667-B1. The screened transport draft loses coverage and contains 902 distant faces.](../evidence/PHerc1667-B1.png)

![PHercParis4-B1. The transport draft covers 75.31 percent of reference faces with 54 distant proposals.](../evidence/PHercParis4-B1.png)

## How the fit works

1. Form a natural cubic chart through the fixed XYZ positions. Interpolate five tangential steps per grid edge. At each step sample 69 gray levels along the chart normal, spaced one voxel apart or two when the native spacing is below 4 µm.
2. Remove a smooth local background. Compare signed fluctuations in overlapping 21-sample windows. Estimate a continuous shift from neighboring scores and reduce the influence of weak, ambiguous and unsupported peaks.
3. Integrate the shifts across each edge in both directions. Discount inconsistent round trips. Fit a scalar displacement field with robust edge penalties, bending resistance and fixed landmarks. Two sets of coefficients and the correction scale were chosen using development regions. No network weights are needed.
4. Test native CT support, local geometry and attachment. The residual is useful for ranking places to inspect. It has no probability interpretation.

Coordinates and gradients of withheld points are unavailable to the fit. The public traces themselves can contain mistakes. The comparison measures geometric agreement with those traces and uses simulated exact landmarks. It establishes neither time saved by an annotator nor readable text.

## Reproduce the comparison

Use a fresh destination and allow substantial space for decoded 128³ CT chunks. The first step downloads the reference meshes and separates the landmark files. The next two phases consume detached inputs. Scoring reopens the reference only after verifying all 24 outputs. Run in this order.

```bash
python -m regions.spatial --meshes cache/mesh --fetch --out output/spatial
for phase in sample predict score
do
  python -m regions.transport "$phase" --out output/spatial --cache cache \
    --meshes cache/mesh --fetch
done
python -m bench.transport_panels --run output/spatial --out output/figures \
  --cache cache --meshes cache/mesh --fetch
```

[Per-region results](../evidence/revised/transport-spatial.json) · [Acquisition and license details](../DATA_SOURCES.md)

For a direct CLI check, add `--compare output/spatial` to the first example, with a new destination. We ran this check on all three B1 cases. It compares XYZ, the initial chart, the support mask, the fixed positions, the inspection score and the displacement gain.

## Retrospective checks on earlier regions

We also replayed the solver on all 32 earlier crops. These influenced development, especially the last 12, and overlap in data source with the experiment above. Use these tables to compare landmark budgets. They offer no independent estimate of generalization.

| Earlier set | Regions | Sparse cubic | Sparse transport | Denser cubic | Denser transport |
|---|---:|---:|---:|---:|---:|
| First | 5 | 34.41% | 63.77% | 41.91% | 71.00% |
| Second | 8 | 39.38% | 74.61% | 49.46% | 81.29% |
| Third | 7 | 39.01% | 69.93% | 49.63% | 75.76% |
| Fourth | 12 | 50.23% | 72.87% | 56.31% | 77.28% |
| All faces | 32 | 42.33% | 70.92% | 50.55% | 76.70% |

Both transport columns use the compact screen. Both cubic controls retain all faces. Totals pool reference faces. Sparse transport had 14,291 distant faces in 161,722 proposals. The denser layout had 10,757 in 161,588. Each layout beat its own cubic baseline on coverage in all 32 regions. On the fourth set the sparse and dense inputs used 49 and 175 coordinates per region.

```bash
python -m regions.fourth prepare --cache cache --fetch --out output/fourth
for layout in sparse curves
do
  for phase in predict score
  do
    python -m regions.prior_studies "$phase" --layout "$layout" --out output/earlier \
      --fourth output/fourth --cache cache --fetch
  done
done
```

[Earlier sparse results](../evidence/revised/transport-sparse.json) · [Earlier denser results](../evidence/revised/transport-curves.json) · [Source studies and exclusions](regions.md)
