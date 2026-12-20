# Finding an intervening sheet on PHerc. 139

[Protocol fixed before the test runs](https://github.com/andreaenea0/scroll-layers/blob/73fa5cb1db432fec2aa8320b238d74d8b8f062e5/recto/winding/protocol.md) · [Code and commands](README.md) · [Geometry counts](geometry.json) · [Second-scan counts](physical.json) · [Paired CT views](panels.md) · [Later raw CT checks](fine.md) · [All 36 nominal steps](catalog.md)

**All 12 simulated removals triggered a proposal. None of the 12 nominally adjacent pairs did.** Across the 12 missing windings, 48.76% of reference vertices were within two voxels of the generated surface, averaged equally by winding. VC3D reached 29.97% from the inner surface and 34.24% from the outer one. A simple method using the same two flanks reached 47.43%.

The second flank matters. The improvement over a method with equal information is **1.33 percentage points**, with gains on all 12 removals. The practical advantage of this tool is strongest when both boundaries already exist. These results do not address unrestricted growth from a single seed.

## Three different questions

1. **Should we attempt a surface?** The lowest share of separated M7 peaks in a removal was 64.52%. The highest share in an adjacent control was 13.26%. The frozen threshold was 50%. This is a within-scroll result. Some segments occur in more than one pair.
2. **How close is it to a withheld mesh?** All 1,401,036 valid target vertices count, including vertices outside the proposal. Scroll Layers beat each one-sided control in 11 of 12 cases. Outward growth did better on winding 34. Inward growth did better on winding 36. We compare to registered meshes, which can include errors and overlaps.
3. **Is the proposed depth supported by a separate scan?** We found more nearby separated centerlines than after translating the same rays by 1.2 mm. This is local material evidence. Individual centerlines carry no winding number.

## Full-surface geometry

All entries are percentages. Recall is measured from the entire registered target to the proposal. Precision reverses the query. F1 is the harmonic mean of the two fractions for each winding, then averaged. Distances are to the nearest point of any triangle of a complete quad. The two thresholds correspond to 18.724 and 37.448 µm.

| Surface | Recall ≤2 | Precision ≤2 | F1 ≤2 | Recall ≤4 | Precision ≤4 |
|---|---:|---:|---:|---:|---:|
| Halfway between flanks | 25.87 | 31.31 | 28.14 | 45.56 | 55.02 |
| VC3D outward | 29.97 | 31.06 | 30.43 | 53.82 | 55.86 |
| VC3D inward | 34.24 | 34.81 | 34.38 | 57.48 | 59.18 |
| Independent local M7 choice | 47.43 | 56.90 | 51.37 | 65.20 | 77.57 |
| Scroll Layers, review | 48.76 | 59.63 | 53.27 | 66.03 | 79.53 |
| Scroll Layers, stricter | 41.61 | 68.35 | 51.14 | 54.77 | 87.54 |

The stricter output trades coverage for higher reverse agreement. Both variants leave holes. The areas in the JSON file measure the surfaces of generated triangles, including parts that may follow the wrong sheet.

The two peak columns below are percentages of active rays with a distinct interior M7 peak. The five central columns measure the primary endpoint on the removed winding. The last two columns concern a separate adjacent-pair run.

| Removed | Target points | Peak % | Midpoint | VC out | VC in | Local M7 | Review | Adjacent | Peak % |
|---|---:|---:|---:|---:|---:|---:|---:|---|---:|
| 24 | 92,317 | 86.70 | 21.07 | 29.73 | 35.49 | 48.11 | 49.06 | 23–24 | 8.96 |
| 26 | 111,436 | 79.64 | 24.68 | 30.68 | 35.13 | 49.03 | 50.31 | 25–26 | 4.67 |
| 28 | 107,710 | 80.49 | 25.53 | 34.23 | 38.63 | 56.77 | 58.29 | 27–28 | 7.59 |
| 30 | 108,164 | 81.52 | 29.14 | 34.23 | 36.96 | 61.29 | 61.82 | 29–30 | 5.96 |
| 32 | 110,535 | 73.78 | 31.02 | 30.96 | 32.92 | 52.22 | 52.67 | 31–32 | 7.93 |
| 34 | 111,701 | 64.52 | 12.91 | 33.41 | 11.65 | 24.35 | 25.63 | 33–34 | 8.79 |
| 36 | 84,160 | 84.47 | 26.83 | 21.57 | 42.62 | 35.69 | 37.87 | 35–36 | 9.84 |
| 38 | 94,194 | 86.67 | 28.90 | 26.92 | 45.41 | 46.17 | 49.70 | 37–38 | 9.65 |
| 40 | 104,980 | 89.26 | 21.87 | 28.96 | 31.39 | 51.10 | 52.56 | 39–40 | 12.77 |
| 52 | 159,516 | 74.99 | 32.85 | 35.87 | 35.73 | 55.25 | 55.32 | 51–52 | 6.51 |
| 54 | 170,876 | 73.88 | 25.66 | 26.31 | 29.57 | 40.98 | 42.34 | 53–54 | 8.77 |
| 56 | 145,447 | 79.24 | 30.03 | 26.73 | 35.34 | 48.15 | 49.49 | 55–56 | 13.26 |

The development set was used for parameter selection. Its seven targets averaged 51.80% for review, 50.76% for the independent local depth choice, 31.28% for outward VC3D and 32.64% for inward VC3D. No development targets enter the 12-case means. The VC3D commands and our own predictions were run separately, then scored using the same [triangle search](distance.cpp). The 45–47 VC3D controls were reproduced with the public wrapper and matched the original run coordinate hashes in both directions.

## Application between 45 and 47

We reproduced [nerln's count](https://github.com/ScrollPrize/villa/issues/1547) of 89,503 identical points out of 109,823 after alignment on the original grids. For the other 20,320 points, the median displacement was 13.72 in the original coordinate frame. The reconstruction uses registered T2 grids and never reads the middle winding. The published w046 cannot be used to grade its accuracy.

| Hypothesis | Full area | Area after excluding overlap | Vertices | Largest connected component |
|---|---:|---:|---:|---:|
| Review | 34.72 cm² | 30.34 cm² | 93,547 | 93,186 |
| Stricter | 30.24 cm² | 26.24 cm² | 84,984 | 84,557 |

We counted a quad as outside the three existing meshes only if every vertex was more than four native voxels from all three. This does not rule out crossings within the quad. This measures **geometric non-overlap**. The amount of genuinely recovered area remains unknown. The two outputs overlap each other. Do not combine their areas.

## Independent acquisition

[7jycwjmbfn-eng](https://github.com/7jycwjmbfn-eng/pherc0139-physical-audit) registered the 1.129 µm scan to the 9.362 µm full scroll. Their v1.0 labels have a pitch of 18.724 µm and a reported median held-out registration error of 4.09 µm. We used the labels only after fitting the reconstruction. The acquisition is independent of the M7 volume, although the labels still depend on registration and image processing.

The table reports the percentage of rays with a predicted crossing within four **native** voxels of a centerline at least six voxels inside the bracket and separated by a non-material sample on either side. Each real and shifted comparison uses the same rays, with complete label validity for both locations. There are 37,163 paired rays on the application and 410,611 across the 12 removals. These percentages pool ray counts. Nearby rays are correlated.

| Surface | 45–47 | Shifted | 12 removals | Shifted |
|---|---:|---:|---:|---:|
| Halfway between flanks | 18.06 | 18.74 | 18.14 | 18.75 |
| VC3D outward | 16.31 | 17.76 | 16.49 | 17.10 |
| VC3D inward | 22.96 | 17.93 | 21.03 | 17.10 |
| Independent local M7 choice | 26.50 | 18.11 | 23.89 | 17.64 |
| Scroll Layers, review | 27.21 | 18.27 | 24.69 | 17.81 |
| Scroll Layers, stricter | 26.94 | 17.70 | 23.15 | 15.84 |
| Published grid | 5.70 | 4.69 | 23.66 | 16.69 |
| Inner flank | 0.00 | 0.00 | 0.00 | 0.00 |
| Outer flank | 0.00 | 0.00 | 0.00 | 0.00 |

On the 45–47 application, review matched 10,111 separated centerlines on the paired footprint. The translated version matched 6,791. The midpoint matched 6,713. The 45–47 advantage over local M7 was 261 rays. Flank scores must be zero by the clearance rule. The published and proposed grids differ in extent, so these fractions combine availability and placement.

Of all 37,567 valid unshifted rays on the application, 15,534 offered any qualifying centerline. Review matched 10,246 of them (65.96% conditional on that evidence, 27.27% of all valid rays). Within the 37,373 valid rays retaining a proposed vertex it matched 10,241. The full and conditional denominators answer different questions.

Across all 413,983 valid unshifted rays on the known removals, review matched 102,354 of 146,830 available separated centerlines (69.71% conditional). The score on the application is lower. The result is consistent with a real intermediate layer in part of the footprint. A displaced, switched or locally duplicated sheet can still pass this test. The mesh remains a hypothesis for inspection. We made no attempt to infer text.

## Reproduce the checks

First run the [reconstruction and removal commands](README.md) with the full native controls. Install Pillow to read the compressed original coordinate images. In the commands below, `proposal` and `compared` are the saved results. `native` contains the test controls. Add the separate study controls there. Use the same input cache throughout.

```bash
python3 -m pip install Pillow
python3 -m recto.winding.overlap proposal --fetch cache
python3 -m recto.winding.vc study native --apprun /path/to/AppRun --fetch cache --m7 /path/to/surface.zarr
c++ -O3 -std=c++17 -fPIC -shared recto/winding/crossing.cpp -o recto/winding/crossing.so
```

Download [labels0139_L1.tar](https://github.com/7jycwjmbfn-eng/pherc0139-physical-audit/releases/download/v1.0/labels0139_L1.tar) and check the [archive digest](protocol.md) before extracting it. Pass the extracted Zarr directory. The study also needs the same public M7 inputs to reconstruct its local and midpoint controls.

```bash
python3 -m recto.winding.physical study labels0139_L1.zarr proposal native second-study --fetch cache
python3 -m recto.winding.physical test labels0139_L1.zarr compared native second-test --fetch cache
```

The [physical measurement file](physical.json) gives three counts per method in each subset. They are the number of finite intersections, matches to any centerline and matches to a separated centerline. Intersections use complete triangles and select the hit nearest the bracket midpoint in a tie between sheets. Sample labels at the nearest L1 center with one native voxel between samples. The exact upper endpoint is included when checking domain validity. The two extra study subsets use a lower-to-published mesh distance of ≤0.5 or >4 native voxels as exploratory proxies. They do not correspond exactly to the original-grid equality test.

[Source credits and data licensing](../../DATA_SOURCES.md)
