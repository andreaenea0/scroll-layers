# An extra turn through PHerc. 211 with one coarse box

Does a contrast-ranked sheet find the **intended winding** on a much more curved strip? Transfer the [single coarse address](ink-box.md) approach to the eight column indices from [the Loupe experiment](loupe-211.md). The earlier methods, reference geometry, three model maps and CT coverage of these sites have been examined in this project. The coarse addresses are known. This is a new selection experiment on known material.

Use the original PHerc. 211 volume 20250821151803, the [mesh 20261028201525](folio_211.py), z=8816 and original column indices 120, 330, 490, 700, 780, 940, 1120 and 1300. Round each **unrounded** site down to its 64³ cell. Only that cell is used at inference. The corresponding 448³ CT boxes start at these native ZYX coordinates

```json
[[8576,3072,3200],[8576,3584,3712],[8576,3968,3840],[8576,3776,3008],[8576,3712,2688],[8576,3456,2496],[8576,3072,3072],[8576,3392,3648]]
```

All fits use CT only for geometry (no M7), the eight overlapping tiles of Ink Box, all 21 levels and the direction-aware Reader V3. Pick one grid using the [fixed contrast × coverage⁴ rule](ink-window.md), without querying individual marks. Score the three controls, the union of up to three suggestions, and failures as well. Unlike a precise point, a coarse cell can legitimately contain several different sheets.

## Evaluation fixed before fitting

**Coordinate clarification before the first fit.** The [initial note](https://github.com/andreaenea0/scroll-layers/blob/c44f733b3cb12f4d8d152cc000562e4a7cf1f218/recto/winding/ink-box-211.md) called the neighborhoods identical. [Loupe](loupe_211.py) takes row 80 of the strip, at z=8928. Here we retain the eight explicitly listed addresses at **z=8816**, row 52. The boxes, geometric rule, model comparisons and thresholds are unchanged. Use the same neighborhood construction at the new center of each location, with radius 160 about the rounded native point and ±60 column indices. For each finite reference position, estimate its normal by central differences on the sampled reference grid. Reject a missing or degenerate normal as a miss. Shoot along that normal and require one intersection within four voxels with unsigned cosine at least √0.5 and no ambiguity within six. Report all hits out of all sites. Use all positions in each box between z=8608 and 9024, at least 16 voxels from its edges, as a second check across **all** windings of the strip. Keep the two denominators distinct. Multiple covered windings can belong to the same folded mesh.

For the requested neighborhood, compare the raw V3 scores in the selected grid to the three published Argus v3, Reader V4 and hybrid seed 43 maps. Use their [existing half-pixel coordinate convention](folio_211.py). Score those accepted sites where bilinear mask support is above 0.99999. Report correlation if there are at least 100 sites and both scores vary. Also report full-denominator correlation with misses assigned zero, treating a constant map as zero correlation in that diagnostic. Model-to-model correlation on a conditional subset does not establish that there is ink.

For successful transfer require **at least 40%** mean geometric coverage in the designated neighborhoods, a higher mean than the two layout controls and a strict improvement over the closest level on at least five of the eight sites. Report every position, including all zeros, and the number of cases where the selected grid covers less than 10% of the intended region. No comparison to the Loupe distance percentages as if interchangeable. Those used a precise point and Euclidean triangle distance.

[Open scan and map identifiers](folio_inputs.py) · [Data and weights](../../DATA_SOURCES.md). Public data and reported measurements CC BY-NC 4.0, original code MIT. No images, new text, grids or maps distributed.

## Reproduction

Use the [Ink Box setup and C99 build](ink-box.md#reproduce-the-17-locations). Also install OpenCV as required by [the strip utilities](folio_211.py).

```sh
python3 -m recto.winding.ink_setup cache/villa-reader
export PYTHONPATH="$PWD/cache/villa-reader:$PWD"
python3 -m recto.winding.ink_box_211 results-211 --cache cache --fetch
```

[Script](ink_box_211.py). Add `--column 120` to run a single location. The cache uses the public scan paths and the pinned mesh and map digests. CT inputs must all be present. No patch is filled with zeros in place of a missing download. Use a new destination and omit `--fetch` to reproduce entirely offline. The public command keeps the proposals for inspection. The test can also be run one location at a time retaining only each folder's `metrics.json`.

`sites` and `hits` refer to the designated neighborhood, `all_sites` and `all_hits` to the complete strip portion inside the cube. Samples without normals remain in the denominator. The first and last sampled rows and columns lack a two-sided derivative. A surface at a different turn can give a poor match to the designated neighborhood and still display signal elsewhere.
