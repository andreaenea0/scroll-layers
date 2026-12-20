# Two tracers at the same four gaps

[Six surface and XY pairs](export-panels.md) · [Results and digests](exports.json) · [Public gap report](https://github.com/ScrollPrize/villa/issues/3076) · [Interleaf 2.0](https://interleaf-papyrus.yjd9g65nvj.chatgpt.site/) · [Data credits](../../DATA_SOURCES.md)

At the three gaps with substantial common coverage, **44,039 of 50,668** common positions on the CT-refined surface fell within two voxels of an external ATLAS-15k trace. Jay Carter's published Interleaf exports did so at **35,143**. On the fourth, highly restricted region Interleaf led **29 to 28**. A separate acquisition of PHerc. 139 also favors the CT refinement on a simple contrast test in all eight boxes from that scroll.

These are exploratory measurements of the **released surfaces**. They do not compare the two editors, pin corrections or annotation time. Interleaf applies conservative masks, including a veto near known traces, and uses M7 with two bracketing meshes. Scroll Layers also uses raw CT, samples at three intervals per input edge instead of two and keeps a wider area. The gaps include our development regions. The ATLAS patches may share source information with M7 and can contain errors. A match can occur on the wrong physical sheet.

## Try it at the reported gap

Run at the repository root with Python 3.10+ and a C++17 compiler. This example needs neither the external comparison download nor ATLAS. It writes two candidate TIFXYZ folders and a report. It leaves the original segments intact.

```sh
python3 -m pip install -r recto/flow/requirements.txt
export OPENBLAS_NUM_THREADS=1
c++ -O3 -std=c++17 -fPIC -shared -DMEASURE_OUTPUT_MESH recto/stack/atlas.cpp -o recto/stack/output_hits.so
python3 -m recto.stack.ridge 139 46 47 fit --duplicate-46 --guard --fetch cache
```

Open `fit/guarded.tifxyz` in VC3D on **PHerc. 139, volume 20250728140407**. Compare with `fit/ridge.tifxyz` at **X 4030, Y 2540, Z 3410**. Follow the line on adjacent sections before adopting any part. The [w046 label duplicates much of w045](https://github.com/ScrollPrize/villa/issues/1547). The adjacent-label exception only permits this specific PHerc. 139 pair. The [earlier w045–w047 experiment](../winding/README.md) uses a different lower input.

For the other three trials use separate folders. The unguarded candidates are the ones scored in the main comparison.

```sh
python3 -m recto.stack.ridge 139 49 51 fit-49 --regional --guard --fetch cache
python3 -m recto.stack.ridge 1447 58 60 fit-58 --guard --fetch cache
python3 -m recto.stack.ridge 1447 60 62 fit-60 --guard --fetch cache
```

## Intersection accuracy

We used the [previously released evaluator](ridge-results.md) between the original mesh vertices. For each gap, subdivide both registered flanks three ways along each axis and connect corresponding samples. Exclude original grid positions. Test all available public ATLAS-15k patches marked for this use in the same scan, 1,178 on PHerc. 139 and 1,282 on PHerc. 1447. Keep valid reference quads whose perimeter edges are each under six voxels. Require an absolute incidence cosine of at least 0.60 and a crossing at least six voxels from each end. Discard positions where qualifying depths differ by more than three voxels. Use the midpoint of the extreme qualifying depths as the reference. Neither output determines this set.

Each method gets the crossing nearest the **bracket midpoint**, without access to the reference depth. We count a hit within two native voxels along the test segment. All eligible positions include misses. Paired scores use only the segments both surfaces cross. A missing prediction scores zero in the all-position column. The median is over paired positions, in voxels. Counts are spatially correlated.

| Scroll and flanks | Eligible | Interleaf hits | Ridge hits | Paired | Interleaf paired hits | Ridge paired hits | Paired median, Interleaf / ridge |
|---|---:|---:|---:|---:|---:|---:|---:|
| 139 · 46–47 | 31,237 | 13,354 | 24,191 | 19,900 | 13,342 | 17,518 | 1.361 / 0.586 |
| 1447 · 58–60 | 29,029 | 12,506 | 25,111 | 16,735 | 12,506 | 15,124 | 1.192 / 0.590 |
| 1447 · 60–62 | 25,464 | 9,296 | 17,684 | 14,033 | 9,295 | 11,397 | 1.429 / 0.778 |
| **Three gaps** | **85,730** | **35,156** | **66,986** | **50,668** | **35,143** | **44,039** | |
| 139 · 49–51 outside w050 | 204 | 29 | 60 | 29 | 29 | 28 | 0.957 / 0.294 |

Interleaf deliberately restricts the last export to X beyond the maximum of w050 plus four voxels. We show the matched region separately. All 29 common positions fall there. The complete results include the entire interval. On PHerc. 1447, excluding the flagged w058 rectangle at rows 30–219 and columns 250–360 leaves **18,956 vs 12,506** hits in 21,950 positions. All 16,735 common positions remain.

**Sensitivity to error tolerance and starting point.** At four voxels, Interleaf leads 13,182 to 13,110 on the shared PHerc. 1447 positions between 60 and 62. On the three pooled gaps, our M7-only fitted seed reaches 36,638 of the same 50,668 positions at two voxels. Applying the same CT operation to a pruned local peak baseline reaches **44,400**, slightly ahead of 44,039. The larger gain comes from using the CT. See the [earlier 30-interval test](ridge-results.md) and [reader test](layer-results.md) for a wider comparison and a case where moving to a brighter surface hurt ink detection.

## Remove repeated crossings

The first comparison allows small floating-point tolerances at edges. We repeated it with a stricter triangle test and rejected positions with hits separated by more than 0.01 voxel on either mesh. This removes ambiguity from the choice of a crossing. On the three intervals, **43,965 vs 35,138** hits remain on **50,589** common segments.

The optional [guard](guard.py) works without ATLAS. It tests *all* sampled segments, including the original grid positions. Where a segment hits at several distinct depths it removes the vertices of every incident face, then drops unused vertices. It checks the remaining result a second time. This can open holes. Passing the test rules out repeated crossings only on the sampled segments and cannot establish global absence of intersections.

| Scroll and flanks | Ridge segments hit | Repeated | Retained hits | Repeated after guard | Area before / after, cm² |
|---|---:|---:|---:|---:|---:|
| 139 · 46–47 | 823,488 | 8,055 | 811,524 | 0 | 35.51925 / 35.03264 |
| 139 · 49–51 | 449,021 | 1,749 | 446,494 | 0 | 17.69673 / 17.60759 |
| 1447 · 58–60 | 608,155 | 4 | 608,132 | 0 | 21.35838 / 21.35782 |
| 1447 · 60–62 | 633,771 | 3 | 633,745 | 0 | 22.19043 / 22.18891 |

## Registered CT

We reused the **16 box origins** in the external release, four per interval. They favor places with many Interleaf vertices. Our sampling grid differs from Interleaf's own report. Take every subdivided segment with midpoint inside the 384³ box, including original grid positions. Keep a position only if both meshes cross the segment. Sample at offsets −1, 0 and +1 along the same direction in native voxels. Average these three values, then repeat six voxels to either side. A peak here means the central average beats both controls. The main and registered comparisons use the original exports and the unguarded ridge.

| Scan and extent | Paired positions | Mean, Interleaf / ridge | Interleaf peaks | Ridge peaks | Boxes with more ridge peaks |
|---|---:|---:|---:|---:|---:|
| Native CT · all four gaps | 49,883 | 102.25 / 116.15 | 22,922 | 32,459 | 16 / 16 |
| January · PHerc. 139 | 21,023 | 93.12 / 108.62 | 11,192 | 15,241 | 8 / 8 |
| April · PHerc. 139 | 1,260 | 116.34 / 138.33 | 835 | 1,089 | 1 / 1 |

The native scan also drives the ridge search, making this a diagnostic of local contrast. The January and April acquisitions were separate from all geometry estimates. We used the [same registration and sampling](../winding/corroborate.py) as in our [multi-turn controls](../winding/clearance.md). Require valid positive samples across the full −12 to +12 profile in each registered scan, for both surfaces. Only part of one box has paired April coverage. Registration error and different resolutions limit the interpretation. Neither local contrast nor ATLAS proximity confirms an unbroken path or readable ink.

## Reproduce the comparison

Download Jay Carter's [Interleaf-Meshes.zip](https://interleaf-papyrus.yjd9g65nvj.chatgpt.site/Interleaf-Meshes.zip) separately. The [comparison](exports.py) checks SHA-256 `a8d1f1a81878db36582fc1eaab088efe1e12d6829a10d6a552f388884c4ca455` and verifies the vertex mask, total and voxel size for each export. Use the same setup as in the reconstruction command above, including `output_hits.so`. The [ATLAS cache](atlas.md) and CT can use many GB. The last two commands only need the scan cache and the external archive.

```sh
python3 -m pip install pyarrow requests imagecodecs pillow
c++ -O3 -std=c++17 -fPIC -shared recto/stack/atlas.cpp -o recto/stack/atlas.so
c++ -O3 -std=c++17 -fPIC -shared recto/winding/crossing.cpp -o recto/winding/crossing.so
python3 -m recto.stack.exports Interleaf-Meshes.zip matched --fetch cache --atlas atlas
python3 -m recto.stack.export_views Interleaf-Meshes.zip fields --fetch cache
python3 -m recto.stack.export_scans Interleaf-Meshes.zip scans --fetch cache
```

[exports.json](exports.json) combines the per-gap files in `matched`, the box lists from `fields` under `windows` and the guard and registered checks in `scans`. `review` is the fitted M7 seed. `ridge` applies [CT refinement](ridge.py) to it. `local_ridge` applies it to local peaks. The pictures come from [export_views.py](export_views.py). [export_scans.py](export_scans.py) generates the additional measurements. A complete local PHerc. 139 M7 Zarr can be supplied as `--m7-139 PATH` on all three commands.

[Credits and data terms](../../DATA_SOURCES.md)
