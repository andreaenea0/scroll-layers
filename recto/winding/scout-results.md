# Where to look next on two public pages

**Both primary tests tied the strongest control.** With 20% of the eligible page area to inspect, Scout found 11 of 18 known centers on PHerc. 343 and 10 of 22 on PHerc. 846B. The strict-shape ranking found the same numbers. It covered more of the boxes. Keep that ranking available. Scout's advantage on the larger set of uncertain locations on 846B was secondary.

[Fixed 343 plan](https://github.com/andreaenea0/scroll-layers/blob/1a57b4eec487d8e1af645ac72d55e4defc4b7d97/recto/winding/scout-343.md#frozen-evaluation) · [Fixed 846B plan](https://github.com/andreaenea0/scroll-layers/blob/1a57b4eec487d8e1af645ac72d55e4defc4b7d97/recto/winding/scout.md#fixed-pherc-846b-test) · [Full counts](scout-results.json)

Each entry gives **center hits / boxes at least half covered by one window**. A window is 384 × 384 pixels. Charge the full area even on a mask edge. The two counts need not refer to the same boxes. The predeclared test required strictly more center hits at 20% than every control, separately for 343 and the 22 sites marked *sure* on 846B.

| Sites | Area | Windows | Proximity | Mean ink | Strict shapes | Scout |
|---|---:|---:|---:|---:|---:|---:|
| 343 · 18 | 5% | 3 | — | 5 / 4 | 1 / 1 | 5 / 5 |
| 343 · 18 | 10% | 7 | — | 9 / 7 | 4 / 4 | 7 / 6 |
| 343 · 18 | 20% | 14 | — | 10 / 8 | 11 / 11 | 11 / 10 |
| 343 · 18 | 40% | 28 | — | 14 / 12 | 15 / 15 | 16 / 15 |
| 846B · 22 sure | 5% | 4 | 0 / 0 | 0 / 0 | 3 / 3 | 4 / 2 |
| 846B · 22 sure | 10% | 9 | 0 / 0 | 4 / 3 | 5 / 5 | 6 / 4 |
| 846B · 22 sure | 20% | 18 | 1 / 0 | 9 / 8 | 10 / 10 | 10 / 8 |
| 846B · 22 sure | 40% | 36 | 2 / 1 | 15 / 13 | 18 / 17 | 15 / 12 |
| 846B · all 41 | 5% | 4 | 0 / 0 | 2 / 2 | 4 / 4 | 5 / 3 |
| 846B · all 41 | 10% | 9 | 0 / 0 | 7 / 6 | 8 / 8 | 11 / 7 |
| 846B · all 41 | 20% | 18 | 2 / 0 | 13 / 12 | 14 / 14 | 18 / 14 |
| 846B · all 41 | 40% | 36 | 8 / 4 | 23 / 19 | 25 / 22 | 29 / 24 |

- **343** had no guides. Its 10,596,904 supported pixels fit 14 windows at 20%. Across 250 random rankings the mean was 3.748 centers and the 5th, 50th and 95th percentiles were 1, 4 and 7. Offsetting every box by up to half a pixel per axis preserved all three method counts. The joined surface was selected for First Letters before this experiment.
- **846B** had 26 guides. Of 51 strict shapes, 29 remained after excluding the visited regions. There were 13,479,564 supported unvisited pixels. All 22 *sure* sites are part of the 41 preliminary boxes. They still await papyrologist review. For the sure set, strict shapes led at 40% with 18 centers to 15. All target centers on both pages were eligible.
- All methods here used the same canvas and area budget per page. The strict control adapts [cabbry's strict-shape rule](https://github.com/cabbry/first-letters-field-notes/tree/f5b4f207bb4e658c7b5bbfb57aa7419abf38ddfd) to window selection with ink as the tiebreaker. The published task and evaluation unit in that work differ. This study measures locations on two preselected pages. Computation still covers the full page. Unmarked material may contain writing.

## Replay and credit

Follow the [343 commands](scout-343.md#run) and [846B commands](scout.md#replay-the-search) with the pinned meshes, annotations and original field notes. Match the Argus v3 directions, default settings and CPU reader. SHA-256 of the slab arrays in H × W × 18 order, uint8 in C order, excluding the NPY headers

```text
ccd82c2f818b02a72454044b95239580d37f8143d2e472de83016dd6f804a8f4  raw343.npy
f612f812ea972908d6e50a0c495e015c84c4cc743a4bdb176a005d4910efde70  raw846.npy
```

[Data sources](../../DATA_SOURCES.md) · [343 surface and boxes by Nieuwlaar](https://github.com/Nieuwlaar/pherc343-first-letters/tree/e8370f1f88a211166056df62ea6fcfffe4a1063e) · [846B mesh, annotations and contributor credits](https://github.com/daviddemeij/pherc0846b-wsmv3-herculabels/tree/537e19ab9586906bb44f9ac8c700082f15c91a6b). Credit Angelotti et al., *Vesuvius Challenge – CT Scans of Herculaneum Papyri*, the Vesuvius Challenge, the surface and annotation authors and ruiconte for Argus. Changes include interpolation, paired reading, area ranking and counting. Derived measurements under [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). No new reading is reported.
