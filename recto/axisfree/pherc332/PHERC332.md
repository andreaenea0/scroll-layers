# PHerc. 332: do these constraints improve the spiral fit?

Yes, in the window we tested. With our chains and lines added to the organizers' own recipe, the share of traced points that the fit places within a quarter of a winding (f025) rises from 44.8% to 53.3%, and each of the 51 hand-traced lines of the benchmark is fitted better.

![Each traced line, base fit against base with our constraints](per-line.png)

| Fit, slices 1600 to 4700, 10,000 steps, seed 1 / 2 | f025 | f05 | Jumps per 1,000 points | Held-out patches satisfied | Held-out fibres: points on a wrong winding, mean of 14 fibres |
|---|---:|---:|---:|---:|---:|
| Base, no hand-traced input | 45.23 / 44.37 | 76.08 / 75.76 | 0.06 / 0.01 | 63.77 / 63.48 | 94.64 / 93.86 |
| **Base + our chains and lines** | **53.06 / 53.45** | **84.24 / 84.59** | 0.03 / 0.12 | **70.16 / 68.30** | 89.87 / 89.65 |
| Base + the winding rays of [windcon](https://github.com/praysimanjuntak/windcon) | 52.05 / 50.91 | 83.85 / 83.32 | 0.10 / 0.12 | 68.48 / 68.97 | 86.05 / 86.92 |

All values in percent, except the jumps. The last column gives every fibre the same weight. Counting their 1,731 points together, the shares are 84.2 / 82.6, 75.8 / 75.4 and 76.1 / 78.8. Volume 20251211183505 of PHerc. 332 (acquisition 20251205210228, 2.399 µm), level 2: 9.596 µm.

The gain in f025 is 7.8 and 9.1 points, 8.5 on average, with a 90% interval from 6.3 to 10.8. The organizers' promotion rule (`eval/promote.py`: at least one point on each seed, interval above zero, no real loss on held-out patches and fibres) says promote. The figure shows the mean of the two seeds. Seed by seed, 47 and 50 of the 51 lines gain. [Every line, both seeds](per-line.csv). In the figure and in that table, points that a fit could not place count as missed: 30 of 152,139, on three lines of our fit with seed 2, none in the base.

## What was run

- The fitter of [villa](https://github.com/ScrollPrize/villa) at 0bddf2757, with the memory fixes of [SirProdigle/windings](https://github.com/SirProdigle/windings) at da1a1337, the organizers' data and settings (WC21, 10,000 steps from scratch) and their frozen scorer, `eval/frozen_s1_scorer` and `eval/promote.py` in the [benchmark's files](https://dl.ash2txt.org/datasets/spiral_datasets/PHerc0332/20251211183505/). On their published fits our copy of the scorer gives their published numbers.
- *Base* leaves out what was made from hand-traced fibres: 172 fibres, 199 strips built on them and 116 anchors in this window. The hand-placed umbilicus and the settings stay, and the settings were tuned on these 51 lines.
- *Our chains and lines* were made from the scan with the public [atlas-phase-unwrap](https://github.com/stephen-side/atlas-phase-unwrap) network and this tool at commit 460fb84, in nine blocks that together read slices 1584 to 4752. No trace, anchor or public winding was used. Among the fitter's recorded settings only the tags of the point collections and the path of the data store differ between base and ours. The number of CPU threads differs too, see below. The loss on winding numbers has the same weight in both, so our marks do not only add to the base. They take the place of 92% of the pairs that this loss drew from automatic fibres (81.4 pairs a step in the base, 6.6 with our marks). The table shows the effect of the whole change. It does not separate what our marks add from what the smaller weight of those fibres does.
- Files, settings, comparisons and the promotion rule were fixed before any score was read, and all scores were read once. The comparison with windcon's rays was not fixed in advance, so read it as a side note.

## What this does not show

- **Absolute winding numbers stay wrong.** With every held-out fibre weighted the same, 86 to 95% of the points carry a wrong number in all three fits, against 17 to 19% in the organizers' whole-scroll fits with anchors. f025 measures each line from its own median and cannot see this.
- The 51 lines all lie on windings 49 to 53, and neighbouring lines follow the same sheets, so they are not 51 independent tests.
- These are numbers for a window and a short fit. Published ones are for the whole scroll, mostly after 25,000 steps, and use 597 held-out patches where the window has 308. Do not put them side by side.
- The held-out fibres are 14. The gain on them comes from three; the other eleven stay entirely on wrong windings.
- The base ran with 6 CPU threads and ours with 16. The fitter's code says that this does not change the result; we did not test it. Up to 16 of 576,565 automatic tracks can change with the machine that loads them.

## Use the files

| File | Content |
|---|---|
| `pherc0332_z1584-4752_relative_windings.json.gz` | 31,759 chains, 157,572 points. `wind_a` rises by one with every sheet outward; the trust of each step is in the metadata |
| `pherc0332_z1584-4752_same_winding.json.gz` | 16,622 lines, 260,410 points, each on one winding |

They are VC3D point collections in voxels of level 2. The scale factor below is the one we used with the organizers' store. Chains that ran toward the umbilicus are already out (701 of 32,460).

The files cover more than the scored slices, 1600 to 4700: 5,295 points of the chains and 6,455 of the lines lie outside them. A line can run up to 20 voxels past the slices that were read. We gave the fitter the files whole. It loaded every point. Its loss on loose strips keeps the longest run of points inside the fitted slices. Points that lie on a fitted surface are used through that surface instead. 1,059 chains and 246 lines entered neither of its losses.

```sh
gunzip -k *.json.gz
vc_object_ingest --db scroll.vcobj --author NAME --derive-uuids $(uuidgen) --volume-uuid 20251211183505 --scale-factor 0.25 \
  --point-collections pherc0332_z1584-4752_relative_windings.json --point-collections pherc0332_z1584-4752_same_winding.json
```

## Sources and licence

The two constraint files, the figure and the per-line table are adapted from Vesuvius Challenge data and come under its licence, [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). The MIT licence of this repository covers the code, not these files.

- Scan: PHerc. 332, volume 20251211183505, from *Vesuvius Challenge - CT Scans of Herculaneum Papyri* (Angelotti, Parsons, Johnson, Dal Prà, Rudolph, Tafforeau, Mirone, Henderson, Schilling, McDonald, Josey, Nader, Parker, Seales), CC BY-NC 4.0 in the [data browser](https://scrollprize.org/data_browser/PHerc0332). Changes: we ran a surface network on it, followed the sheets and wrote points and winding steps. No scan data is in the files.
- Traced lines and scorer: the organizers' PHerc. 332 spiral-fit benchmark. The table holds one share per line and fit, no coordinates.
- Surface network: atlas-phase-unwrap by stephen-side, code and weights v2.0.0, MIT, on the DINOvol backbone of the Vesuvius Challenge team. The published list of its labelled patches, ATLAS-15k, does not name PHerc. 332. The backbone was pretrained without labels on many scrolls, this one included. We have not traced its ancestry further.
