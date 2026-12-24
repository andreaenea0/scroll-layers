# Scroll Layers

**Find ink before tracing the sheet.** Start with a raw 256³ CT crop. A CPU pipeline estimates a 3D ink field, ranks up to three candidate sheets and opens them over the original CT for editing in VC3D. No input mesh, axis or starting point is required.

**[Let the ink choose a sheet](recto/winding/ink-window.md)** · [Try one coarse region](recto/winding/ink-box.md#try-the-coarse-search) · [Check writing against public strokes](recto/winding/ribbon-strokes.md)

**[December results and demo](DECEMBER.md)** · [52 published signs on five scrolls](recto/winding/ink-signs-results.md) · [Three scrolls side by side](DECEMBER.md#can-it-locate-ink-before-a-surface-exists) · [Trace one sheet through six marks](recto/winding/ink-tie-results.md)

[One click to a curved ink view](recto/winding/ink-loupe.md) · [One mark to a connected grid](recto/winding/ink-phase.md) · [Read the fitted sheet with V3](recto/winding/read-one.md) · [Edited TIFXYZ to OME-Zarr](recto/winding/render-compat.md#render-a-sheet-for-a-zarr-reader) · [Known writing on 172 and 846B](DECEMBER.md#from-a-field-of-scores-to-known-writing)

**[Run the PHerc. 841 demo](recto/winding/hunt-demo.md)** · [Open a VC3D Focus in native coordinates](recto/winding/ink-focus.md) · [Local Zarr](recto/winding/ink-hunt.md#local-use) · [Return saved edits](recto/winding/ink-store.md#return-a-saved-edit-to-the-original-scan) · [Compare real CT sections](#inspect-the-material) · [More tools](#choose-a-starting-point) · [Data licenses](DATA_SOURCES.md)

**[Copy a point from VC3D to your browser](recto/winding/point-web.md#trace-from-a-vc3d-focus)** · [Download the HTML tool](https://github.com/andreaenea0/scroll-layers/raw/refs/heads/main/recto/winding/point-patch.html). Try **PHerc. 841 → Download & trace**, or paste a public scan URL and Focus XYZ. One 128³ cube needs at most 16 MiB of CT. Inspect the paths in linked sections, mark your preferred route and export an editable TIFXYZ in the original coordinates. No installation or model weights.

After [installing the CPU dependencies](recto/winding/hunt-demo.md#install), run from this repository's root. The command checks the public inputs and writes the CT, ink volume and native TIFXYZ surfaces to a new folder.

```sh
python3 -m recto.winding.hunt_demo trial --cache cache --fetch
```

Add [`--appimage "$app"`](recto/winding/hunt-demo.md#run-one-of-these) for an editable project with the pinned Linux build. With cached inputs our offscreen run took 205 seconds on one CPU reader thread. **Check the surface in XY before relying on any ink response.**

## 3D ink without an input surface

Give [Ink Cube](recto/winding/ink-panels.md#run-on-a-cube) one **256³ uint8 scan crop**. It creates its own local surfaces, evaluates them from both sides with a frozen ink reader and returns a score at each native voxel. Use `--axis-free` when you have no scroll axis, mesh or guide. [Open a prediction over the original CT in VC3D](recto/winding/ink-cube.md#open-a-new-vc3d-project-with-the-score-already-attached).

[Search any box in a local Zarr scan](recto/winding/ink-region.md) to blend neighboring crops and put the scores directly over the CT in VC3D. A large job can resume from cached tiles.

On [526,496 labelled cells across three scrolls](recto/winding/ink-panels-results.md), both raw-cube methods saw only CT. Ink Cube improved the two measures below on PHerc. 500P2 and 841 and lost on 9B.

| Equal weight per scroll | [Ink in 3D contrast](https://github.com/HTC682/ink-in-3d/tree/e6c80d47f83d19d056ad8aad7da31a146c3afa03) | Ink Cube |
|---|---:|---:|
| Average precision on the reference surface | 0.53120 | **0.60895** |
| Positives above the mean of both ±12-voxel probes | 77.91% | **88.07%** |

The offset probes have no separate labels. The methods use different readers and tiling. With [the same Reader V4 checkpoint](recto/winding/ink-panels-v4-results.md) Ink Cube reaches 0.54620 AP and 82.31% on the center check. [Protocol](recto/winding/ink-panels.md) · [Per-scroll results and local comparisons](recto/winding/ink-panels-results.md#all-regions-including-the-loss) · [Render the full comparisons locally](recto/winding/panel-board.md)

![PHerc. 841. Full validation grid, reference labels and the two CT-only predictions on one scale.](recto/winding/panels/PHerc0841.png)

[All three panels, including the loss on 9B](recto/winding/ink-panels-results.md#view-all-three-panels) · [Data and changes](recto/winding/panel-board.md). Angelotti et al. / Vesuvius Challenge, HTC682 and Scroll Layers, [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/).

**Can the detector separate nearby ink and blank points?** On [PHerc. 841 with an external scoring script](recto/winding/ink-depth-results.md), Ink Cube ranked the ink point higher in **81.48%** of comparisons at about 0.19 mm, against **62.66%** for the best of seven reference settings. Centered AUC was **0.8572**. Using [the same frozen Reader V3](recto/winding/ink-depth-v3-results.md) as ViewsEngineer’s ink3d, Ink Cube scored 0.85371 versus their reported 0.8257 by default and up to 0.8285 in development. The two displaced bands still reached 0.725 and 0.785. This is one previously studied patch with overlapping meshes.

### From an ink peak to a surface

**Need to stay on one sheet across crops?** [Ink Span](recto/winding/ink-span.md) exports one connected TIFXYZ, a CT image and an optional ink map. Start with one XYZ point or a common peak from all tiles. Check the seams in the original CT.

**No starting point?** [Ink Hunt](recto/winding/ink-hunt.md) ranks candidate sheets directly from a CT crop. It writes up to three TIFXYZ grids for inspection. Across [55 selected contexts](recto/winding/ink-hunt-results.md), they came within four voxels of 45.56% of the labelled ink positions against 34.01% for the strongest control. On [12 CubeInk contexts on PHerc. 139](recto/winding/ink-hunt-139-results.md) the method lost the primary comparison, 44.25% vs 45.69%. [Open the CT, ink and editable surfaces together in VC3D](recto/winding/ink-store.md). On the PHerc. 841 example the full run from a raw Zarr crop to the first open project took 200 seconds with one CPU reader thread. [Return a corrected sheet to the original scan](recto/winding/ink-store.md#return-a-saved-edit-to-the-original-scan) with one command.

[Ink Trace](recto/winding/ink-trace.md) turns a point in the CT or an Ink Cube peak into a connected TIFXYZ for VC3D. On [55 crops](recto/winding/ink-trace-results.md), starting on the known sheet, 75.16% of the other reference positions fell within four voxels. Taking the original Ink Cube level through the point gave 67.62%. Check the starting point in XY. A four-voxel shift can halve the near-hit rate. [Test against One Point](recto/winding/one-point-results.md) for a separate comparison that also checks edge lengths.

**Changed the surface?** [Transfer a saved ink map](recto/winding/ink-shift-results.md) into a different TIFXYZ chart without running the reader again. On the shared part of two PHerc. 306B reconstructions, the preview correlated at 0.940 with a fresh prediction by the same model. The correction using multiple depths performed worse.

**Already have a page?** [Scout](recto/winding/scout.md) ranks places outside visited boxes for inspection, using opposed ink maps. It returns a list of nonoverlapping windows and optional VC3D points. Its PHerc. 846B test is in progress.

### When the scroll axis is available

A direction from the axis lets Ink Cube evaluate just one side of each local surface. On **60,213 PHerc. 841 validation positions** using the [public PR #2877 protocol](https://github.com/ScrollPrize/villa/pull/2877), it improved both AUCs on every segment relative to the published [Bridge scores](https://github.com/ericnyt/vesuvius-3d-recto-stos/blob/c322b77e830dde5fef8e264a37d8a7601706ea9f/eval/pr2877_pherc0841_exact.json). Both use the same frozen Argus v3 reader.

| Mean per segment | Bridge | Ink Cube |
|---|---:|---:|
| AUC at the annotated point | 0.75032 | **0.88113** |
| AUC for max within ±4 voxels | 0.81166 | **0.87518** |

We developed on w00 and scored the two other segments after freezing the method. Some contrast persists away from the annotated sheet. Treat this as a way to find candidate regions. [All tiles, limitations and depth profiles](recto/winding/ink-841.md) · [Reproduce a dense cube](recto/winding/ink-cube.md#quick-check-on-pherc-841)

On [40,000 positions from PHerc. 1447](recto/winding/ink-1447.md), the same model reached 0.79418 point AUC and 0.78999 band AUC. It trails RectoInk 16 on the reported band measure. At 80% recall on the surface, half the probes away from positive origins still triggered.

[**Try the overlay in VC3D**](recto/winding/ink-cube.md#inspect-an-ome-zarr-volume-and-mark-locations-in-vc3d). Generate a CPU prediction and open the CT and score in a separate project. The [native overlay](recto/winding/ink-cube.md#show-the-score-over-the-original-ct-in-vc3d) also works in full-volume voxel coordinates. We recovered all 912,384 expected pixel values across 11 planes with the VC3D renderer.

### Which sheet carries the ink?

We checked [all 207,417 pairs in OneSheet Duet](recto/winding/ink-duet-results.md), a public test with separate labels on two nearby surfaces. Ink Cube used raw CT and the outward direction. The supplied surface readers used the published meshes. All methods scored every endpoint. Each scroll gets equal weight.

| Input | Method | Average precision ↑ | Mixed pairs ordered correctly ↑ | Blank partner hit at 80% recall ↓ |
|---|---|---:|---:|---:|
| CT | STOS | 0.29072 | 54.60% | 75.75% |
| CT | Lift9 v11a | 0.28700 | 49.20% | 78.67% |
| CT and orientation | **Ink Cube** | **0.76732** | **84.90%** | **22.36%** |
| CT and known surfaces | Reader v3 | 0.78775 | 85.74% | 16.72% |
| CT and known surfaces | Argus v3 | 0.79666 | 86.27% | 17.36% |

Ink Cube's blank-partner error was 8.71% on PHerc. 841 and 36.00% on PHerc. 1447. These scrolls were studied earlier. Adjacent samples share strokes. The test does not establish a new reading. [Frozen plan](https://github.com/andreaenea0/scroll-layers/blob/8e8dadc43d9b806d4768fdde70316933630d696b/recto/winding/ink-duet.md) · [Run with Duet's own scorer](recto/winding/ink-duet.md#run) · [Local changes of side](recto/winding/ink-rank-results.md)

## Trace a long strip between marked contours

**Two ends and a known turn count.** [Turn Axis](recto/winding/turn-axis.md) estimates the winding center and spacing directly from CT. On PHerc. 211 it recovered at least 80% of eligible positions within four voxels in **28 of 36** new mark-placement trials, versus 3 with [Turn Pair](recto/winding/turn-pair.md). The nominal grid spans 2.18 cm². All trials use the same reference-informed CT window. Six failed or flagged reconstructions count as misses. [Transfer to PHerc. 343 failed](recto/winding/turn-axis-343.md#transfer-result).

[Folio](recto/winding/folio.md) fits a TIFXYZ to the raw CT between two sparsely marked XY slices. On a [published strip of PHerc. 211](recto/winding/folio-211.md) it produced a continuous 2.17 cm² grid from 56 simulated marks, including extra marks at difficult bends. Correlation with the published Argus prediction rose from 0.476 for a loft to **0.902**. With only 10 marks per band on [PHerc. 1203](recto/winding/folio-1203.md), only 28.4% of test positions fell within four voxels.

[Trace from one section](recto/winding/geodesic.md) by aligning the CT evidence from neighboring planes. On the same PHerc. 211 development strip with ten simulated marks, **82.06%** of reference positions at least 40 voxels away were recovered within four voxels, up from 64.53% with local evidence. The marks were selected with the known shape. [Transfer to PHerc. 1203 failed](recto/winding/geodesic.md#transfer-results) with only 7.25% within four voxels at long range using five marks.

With [only one marked slice](recto/winding/carry-results.md), the strongest one-guide result on that PHerc. 211 strip kept a Reader v4 correlation of 0.713 versus 0.714 with two slices. The long-distance transfer test failed. [Compare six surfaces using one fixed 3D ink field](recto/winding/folio-cube-results.md).

## Extend four marks on raw CT

[Relay](recto/winding/relay.md) takes a short guide in [Scroll Trace](https://github.com/RadmehrVafadar/scroll-trace/tree/38d6f8e437cdcd8978516e0b15588d3759ad276e) and advances Spatial v5 in overlapping steps without asking for more marks. It returns one TIFXYZ. This costs four additional local predictions.

On Scroll 1, [13 regions](recto/winding/relay-results.md) and [19 more at eight other heights](recto/winding/relay-check-results.md) gave the same result in **all 32 regions**. At distances of 26–64 voxels, Relay hit the target more often and neighboring sheets less often. Across 2,023 guides and 2,228,561 eligible positions, other-sheet hits fell from 97,590 to **39,410** (−59.6%). Target hits rose from 90.35% to **92.77%**.

[Get a VC3D review point](recto/winding/relay-check.md) with no extra predictions. On the 19-region transfer test the first 20% of traces in the queue contained **66.8% of the remaining other-sheet hits** across the full width. Sorting by depth jumps found 42.9%. The marker alone often misses the exact position.

### Where two layers almost merge

[Follow the two layers together](recto/winding/ribbon.md) from two entry marks. On [256 compressed sites of PHerc. 332](recto/winding/ribbon-results.md), both exits were within two voxels in 188/512 directional trials versus 105 for the initial guide. With two more marks after the contact, the four-mark solver recovered both layers in 63.13% of central rows versus 46.32% for blended one-way traces. Wrong-side warnings rose from 59 to 307. The latter occurred on seven sites. The test assumes a known contact location. Review both point collections against CT before continuing.

## Try one point

The Disk tracer follows M7 surface predictions from one landmark. It returns a new TIFXYZ segment and 17 CT planes for an ink reader. Run in the repository root with Python 3.12 and a C++17 compiler on Linux. This PHerc. 139 example fetches only the nearby public scan and prediction blocks.

```sh
python3 -m pip install -r recto/flow/requirements.txt
python3 -m recto.winding.disk_point demo --xyz 4187 2743 4471 --fetch cache --build --layers \
  --surface PHerc0139/representations/predictions/surfaces/20250728140407-surface-20260413222639-surface-m7-L0-th0.2.zarr/0
```

Open `demo/review.tifxyz` as a separate segment on volume `20250728140407`. Step through the XY slices at the edges of the patch. A continuous-looking trace can switch layers near a contact. For the reader, use `demo/layers.npy` and `demo/valid.npy`. Omit `--layers` to skip CT downloads. [Other scrolls and coordinates](recto/winding/disk.md) · [Sampling convention](recto/winding/disk-reader-plan.md)

## Does the extra surface help a reader?

**Reference update.** HercuLabels replaced four files used in the original test below. [Excluding all 55 affected windows](recto/winding/disk-revision.md) leaves 49 on three scrolls. The primary score is 51.07% for Disk versus 39.02% for Seed Surface. Distant mesh hits also increase, from 2 to 534. The revised labels still need a new run.

We started at the same non-ink XYZ in [Vesuvius Seed Surface](https://github.com/guge1930702070-ui/vesuvius-seed-surface) and Scroll Layers Disk. We used the same public M7 input, raw CT, frozen Reader V4 and labels. Across 104 windows on **five scrolls**, Disk supplied predictions at 9,137 of 9,437 ink positions, up from 6,355. The [primary score fixed before evaluation](recto/winding/disk-reader-plan.md) gives missed ink zero credit.

| Mean per window | Seed Surface | Disk | Disk wins / ties / losses |
|---|---:|---:|---:|
| AP with zero credit for missed ink | 38.19% | **50.28%** | 70 / 3 / 31 |
| Standard AP, missing scores tied last | 44.99% | **51.09%** | 59 / 3 / 42 |
| AP on common predictions, 75 eligible windows | 59.25% | **60.69%** | 40 / 0 / 35 |

Most of the gain comes from extra coverage. Among 48,466 evaluations of ink and non-ink positions, the number of mesh intersections within two voxels rose from 21,326 to 27,829. Large errors also increased from 283 to 1,518 (over eight through 24 voxels). The windows overlap and were selected around known ink. [All 104 results and failure cases](recto/winding/disk-reader-results.md) · [Geometry check on the same strokes](recto/winding/strokes-results.md)

## Start without landmarks, or repair an existing mesh

| Input | Tool and evidence |
|---|---|
| A 256³ uint8 crop and the direction away from the scroll axis | [Predict 3D ink on CPU](recto/winding/ink-cube.md) with no input surface. [Check localization on two scrolls](recto/winding/ink-profiles.md). |
| A solid TIFXYZ from any tracer | [Flatten at physical scale](recto/winding/rectify.md) and map every sample back to the original triangles. [111 ATLAS tests on 28 scrolls](recto/winding/atlas-fit.md) against stock libigl SLIM. |
| A PHerc. 139 M7 volume, without a seed | [Extract rectangles](recto/winding/windows.md) with no holes. Three examples exceed 1 cm² each. [Locate weak joins on two scans in VC3D](recto/winding/windows.md#check-every-joint). |
| A PHerc. 139 M7 volume | [Grow a connected 306.54 cm² proposal](recto/winding/extended.md). Inspect the [disputed connection](recto/winding/contact.md) before trusting the turn count. |
| A PHerc. 1447 volume | [Extract multiple sheets](recto/winding/fan.md). With 80 outputs each, best-grid coverage within two voxels averages 52.49% vs 37.24% for HoloLock across 16 ATLAS patches. |
| Two known surfaces | [Recover up to three in between](recto/stack/interval-results.md#try-a-review-patch). Lower MAE on 10 of 14 follow-up targets against Scroll Between, using the same rays. |
| A hole in a TIFXYZ | [Repair the gap](docs/mend.md) and [compare to VC3D Inpaint on 141 masks](docs/profile-results.md). |
| A point on PHerc. 139 | [Trace a larger sector](recto/winding/sector.md) and check CT sampling on 61 sites. |

## Inspect the material

PHerc. 1447, ATLAS 392, the highest-coverage case for our moving fan. Left to right, each view shows the reference, Scroll Layers and HoloLock 0.5.1 on native CT. The next row shows the same area in XY. Missing samples appear black.

![Reference fibers, moving fan and HoloLock in the same frame](evidence/fan-392-surface.png)

| Reference | Scroll Layers | HoloLock |
|---|---|---|
| ![Reference section](evidence/fan-392-xy0.png) | ![Moving fan in XY](evidence/fan-392-xy1.png) | ![HoloLock in XY](evidence/fan-392-xy2.png) |

**Where HoloLock wins.** At ATLAS 389 the same comparison gives 42.94% to Scroll Layers and 47.27% to HoloLock. For these figures the best grid is chosen with knowledge of the reference. [All 16 patches, both losses and XY sections](recto/winding/fan-panels.md) · [Effect of changing the export limit](recto/winding/fan-results.md) · [PHerc. 139 comparison led by HerculeX Trace](recto/winding/sweep-results.md)

![Reference, moving fan and HoloLock at the losing site](evidence/fan-389-surface.png)

| Reference | Scroll Layers | HoloLock |
|---|---|---|
| ![Reference section](evidence/fan-389-xy0.png) | ![Moving fan in XY](evidence/fan-389-xy1.png) | ![HoloLock in XY](evidence/fan-389-xy2.png) |

<details>
<summary>More unwrapping methods, CT comparisons and edge tracing</summary>

## From one XYZ point to a review surface and CT layers

For PHerc. 139 [extract a small sector](recto/winding/sector.md) directly. No survey is needed.

```sh
python3 -m pip install -r recto/flow/requirements.txt
python3 -m recto.winding.sector_point point --xyz 4187 2743 4471 --build --fetch cache --layers
```

On 61 familiar sites the sector returned 60 surfaces versus 55 previously. On their 55 common sites Reader V4 average precision rose from **73.48% to 82.19%**. The sector also made more large geometric errors. [All scores and a case where high AP is misleading](recto/winding/sector.md#geometry-checked-separately).

### Earlier survey approach

[Try one coordinate on PHerc. 139](recto/winding/anchor.md) · [Reader V4 evaluation](recto/winding/anchor-plan.md)

```sh
python3 -m pip install -r recto/flow/requirements.txt
python3 -m recto.winding.anchor survey-point --xyz 4187 2743 4471 --survey survey --build --fetch cache --layers
```

Open `survey-point/review.tifxyz` in VC3D on volume `20250728140407`. The point chooses a connected surface from M7 across three adjacent height blocks. The same run samples 17 raw CT layers for a reader. On a first run allow several GB of downloads. The survey is reusable.

In a [test specified before scoring 31 separate windows](recto/winding/anchor-results.md), the point-based tracer returned a surface at **28 of 31** sites. With identical support, smooth sampling raised mean Reader V4 average precision from **61.52% to 70.15%**, winning 24 of 28 pairs. Sampling on the entire registered mesh reached 81.16%. These are known labels on PHerc. 139. [Earlier development results](recto/winding/anchor.md#development-results).

## Make a review mesh from M7 alone

[Run a small example](recto/winding/unroll.md) · [Grow the full grid](recto/winding/extended.md) · [Inspect a disputed contact](recto/winding/contact.md)

On PHerc. 139 one connected grid spans **8.998 turns** and contains **306.54 cm²** of proposed surface. It grows from M7 without hand marks or input meshes. It writes TIFXYZ for VC3D in acquisition `20250728140407`. The span is angular extent across the grid. The longest run at a fixed height covers [2.947 turns without gaps](recto/winding/bands.md). Physical continuity through the [disputed branch](recto/winding/contact.md#remove-the-uncertain-part) is uncertain.

**Find places to review.** Of that area, 94.51 cm² stays more than four voxels from 2,975 comparison grids. The largest separated patch exports as a single **9.99 cm²** segment. [Inspect it in two CT scans and corresponding cross-sections](recto/winding/extended.md#inspect-the-separated-patch). This measures distance from the comparison set. It does not establish new coverage.

```sh
python -m pip install -r recto/flow/requirements.txt
python -m recto.winding.unroll pilot --build --fetch ../cache --slabs 2 --tifxyz
```

The smaller example gives 56.37 cm². Run from the repository root on Linux with Python 3.10+ and a C++17 compiler. [Check how the trace handles sheet contacts](recto/winding/unroll.md#how-to-inspect-a-point) · [Reader V4 scores and limitations](recto/winding/chart-reader.md)

On the extended chart a single known location per test window sufficed to choose a turn at **15 of 30** sites. On those 15, Reader V4 averaged **60.91% AP** on previously labeled ink, against **41.13% and 42.15%** at offsets of ±12 voxels. [The earlier two-neighbor method](recto/stack/layer-results.md) covers more sites and scores higher on common ones.

## Trace a volume without a starting mesh

On PHerc. 1447 the [moving fan example](recto/winding/fan.md) produces 80 review grids totaling 49.42 cm² from the public M7 prediction. **20 grids exceed 1 cm²** by the [HoloLock area convention](recto/winding/fan.md#size-and-continuity).
On a [test defined before scoring](recto/winding/fan-plan.md), one exported grid covers on average **52.49% vs 37.24%** of each ATLAS patch within two voxels. Scroll Layers leads our HoloLock 0.5.1 rerun on 14 of 16 patches and all three registered windings. The lead narrows when we [limit the total area or compare all 1,600 grids](recto/winding/fan-results.md#how-much-does-the-export-rule-matter).

**ATLAS 392** from left to right shows CT on the reference, Scroll Layers and HoloLock. Black includes gaps and masked regions. [Inspect the same XY sections, the two losses and the other patches](recto/winding/fan-results.md).

![Reference, Scroll Layers and HoloLock on one CT crop](evidence/fan-392-surface.png)

## Inspect the fibers on a grid from any tracer

The [optional CT correction](recto/winding/drift.md) preserves the input mask. It improves agreement with 176 of 182 ATLAS patch and method pairs on PHerc. 139 and PHerc. 1447. It also **reduces** agreement with the numbered surfaces and hurts Reader V4 on the multi-turn chart. Keep the original mesh.

On [PHerc. 139 with matched M7 input](recto/winding/sweep-results.md), HerculeX Trace leads our cylindrical sweep by 71.28% to 69.87% mean single-grid coverage within two voxels of an ATLAS patch. With the correction our sweep reaches 81.47% and Trace reaches 84.39%. [Reproduce the CT comparisons at the median and the extremes](recto/winding/sweep-panels.md).

## Move a TIFXYZ onto its CT face

[Try one public crop](recto/stack/refit.md#recreate-one-input-from-public-data) · [Compare three methods in surface and XY views](recto/stack/refit.md#same-scale-views) · [Measurements](recto/stack/refit.json)

Use a single existing mesh with local CT or streamed PHerc. 139 and PHerc. 1447 scans. The command keeps the source intact. No M7 or flanking grids are required.

```sh
python -m recto.stack.refit source.tifxyz review --scroll 139 --fetch cache
```

| Interleaf input | HoloLock 0.5.1 | Scroll Layers |
|---|---|---|
| ![Original surface](evidence/refit-58-input-surface.png) | ![HoloLock surface](evidence/refit-58-hololock-surface.png) | ![Refitted surface](evidence/refit-58-refit-surface.png) |
| ![Original in section](evidence/refit-58-input-xy.png) | ![HoloLock in section](evidence/refit-58-hololock-xy.png) | ![Refitted in section](evidence/refit-58-refit-xy.png) |

Across 19 matched crops, **13,746 of 16,060** originally covered rays land within two voxels of an ATLAS-15k reference after refitting, compared with **11,410** on the input, **10,022** with HoloLock's default single-segment refinement and **11,000** with [more local smoothing](recto/stack/refit.md#a-shorter-smoothing-distance-in-hololock). At four voxels the unchanged input leads by 44. [Check selection and limitations](recto/stack/refit.md#matched-crops).

## Inspect the gap at PHerc. 139, Z 3410

[Generate both the full and guarded meshes](recto/stack/exports.md#try-it-at-the-reported-gap) · [See six pairs of surface and XY views](recto/stack/export-panels.md) · [Check the result in other scans](recto/stack/exports.md#registered-ct)

These two proposals use the same w046 and w047 meshes. The first row shows the native CT sampled on each surface. The second shows the same transverse slice with each predicted intersection.

| Jay Carter · Interleaf 2.0 | Scroll Layers · CT refinement |
|---|---|
| ![Interleaf sampled CT](evidence/exports-46-0-interleaf-surface.png) | ![CT-refined surface](evidence/exports-46-0-ridge-surface.png) |
| ![Interleaf in amber on XY](evidence/exports-46-0-interleaf-xy.png) | ![CT refinement in mint on XY](evidence/exports-46-0-ridge-xy.png) |

On three gaps with substantial paired coverage, Scroll Layers places **44,039 of 50,668** common crossings within two voxels of an external ATLAS-15k trace. Interleaf reaches **35,143**. Interleaf wins **29 to 28** on the restricted fourth gap. The CT-refined method has access to raw data and a finer grid. The [comparison](recto/stack/exports.md) uses public, unedited outputs and measures geometry. The [ink test](recto/stack/layer-results.md) favors keeping our original M7 estimates available too.

## Try a real gap in VC3D

The [PHerc. 814 example](docs/mend.md) proposes 145 vertices in three holes and leaves two distorted regions open. All 40,621 known vertices stay fixed. Run from the repository root with Python 3.10+.

```sh
python -m pip install numpy scipy tifffile imagecodecs numcodecs
python -m recto.flow.mend example review-814 --fetch ../cache
```

Open `review-814/candidate.tifxyz` in acquisition `20250804134230` and load `review-814/check.vcobj` for the three inspection points. [Use a different surface](docs/mend.md#use-your-own-chart) · [See the 348 real holes](docs/mend.md#real-missing-regions)

**What improves?** On [141 earlier VC3D Inpaint tests](docs/profile-results.md#earlier-vc3d-inpaint-cases), matching neighboring profiles left a pooled normal error of 1.79 voxels, against 3.79 for VC3D Inpaint with the published normal grids. It was better on 119 gaps and worse on 22. An earlier version of this page gave 5.48 for Inpaint: [those runs had no normal grids](docs/paired.md#correction-22-december-2026). On a new fine-grid test with raw CT, it reduced XYZ error against biharmonic interpolation in **349 of 356 gaps**. A separate irregular-mask test failed its coverage requirement. [All scores, examples and failures](docs/profile-results.md) · [Frozen tests](docs/profile-plan.md)

## Trace one missing winding at finer spacing

[Compare the fibers and the XY section](recto/stack/ridge-panels.md) · [Run the CPU reconstruction](recto/stack/ridge-results.md#reconstruct-an-interval) · [All 30 intervals](recto/stack/ridge-results.md)

On PHerc. 139, correcting the trace with raw CT raised agreement within two voxels of an ATLAS-15k crossing from **63.77% to 84.39%** across 891,076 off-grid positions. A local peak detector rose from 65.88% to 84.67% with the same correction. Both refined methods missed all 846 test positions at interval 47.

For [ink ranking](recto/stack/layer-results.md), keep the original proposal. Across 27 annotated regions on four withheld windings, Reader V4 averaged 79.42% AP before correction and 78.19% after. The neighboring surfaces scored 47.07% and 50.32%. The gate declined three other regions. These are tests on known annotations.

## Trace three missing windings

**[Trace three missing sheets in one run](recto/stack/README.md)** · Given only w058 and w062 plus M7 on PHerc. 1447, the middle prediction recovered **37.90% of w060** within two voxels. Local M7 reached 35.45% using both boundaries. Two successive VC3D neighbor steps from one boundary reached 20.42% outward and 18.55% inward. On six PHerc. 139 middle sheets the corresponding means were 38.34%, 32.47%, 17.62% and 22.51%.

[All 19 targets and failures](recto/stack/results.md) · [Compare the CT on each surface](recto/stack/panels.md) · [Check the two unnumbered gaps](recto/stack/checks.md) · [Compare 6,820 ATLAS crossings](recto/stack/atlas.md) · [Fixed test plan](recto/stack/protocol.md)

[Earlier fine-grid results](docs/dense.md) · [Six trials with paired CT views](docs/dense.md#what-changes-in-the-ct)

## Which face reaches w035 at the PHerc. 139 gap?

[Trace X542 in both native CT frames](recto/winding/x542.md) · [Paired sections](evidence/x542-paired.png) · [Results and controls](evidence/x542.json)

One point in the lower split gives an editable 1.77 mm² surface without winding labels. At the far end, the outer wall is closest to w035 at all 831 samples where the reference meshes separate. The opposite wall has zero such matches. Including overlapping ends reduces the outer-wall count to 3,397 of 4,047. This gives a trace to inspect at [Villa #2167](https://github.com/ScrollPrize/villa/issues/2167). The winding identity at X542 remains open.

## A candidate sheet between w045 and w047 of PHerc. 139

[Download the review mesh](https://raw.githubusercontent.com/andreaenea0/scroll-layers/main/recto/winding/ph139-45-47-review.zip) · [Download the stricter subset](https://raw.githubusercontent.com/andreaenea0/scroll-layers/main/recto/winding/ph139-45-47-supported.zip) · [Reconstruct it](recto/winding/README.md) · [Inspect eight CT comparisons](recto/winding/panels.md)

The [published w046 overlaps w045](https://github.com/ScrollPrize/villa/issues/1547). We took the two surrounding grids, tested for a separate peak in the public M7 volume, and traced a **34.72 cm² candidate**. Its identity around the turn remains unresolved. Open it separately in the 9.362 µm scan `20250728140407`. The two downloads overlap.

[Inspect the disputed block in two scans](recto/winding/split-check-results.md). Where w046 and the candidate diverged by more than eight voxels, both scans showed a peak near the candidate alone on 750 of 2,966 comparable rays and near w046 alone on 216. The tool selects 20 pairs of points for review in VC3D.

[Survey of all 36 consecutive pairs](recto/winding/catalog.md) · [Check the candidate in a second CT acquisition](recto/winding/fine.md). On 41,732 comparable profiles, 21,386 proposed crossings had support from separated material. A 128-voxel shift still gave 15,108 matches. The strongest supported patches are fragmented.

In a [predeclared test](recto/winding/protocol.md), the tool proposed a surface in **12 of 12** simulated removals and declined **12 of 12** nominally adjacent pairs. Within two voxels it covered 48.76% of the withheld surfaces on average. VC3D reached 29.97% from the inside and 34.24% from the outside. A local method using both sides reached 47.43%. [All cases, misses and independent scan checks](recto/winding/results.md)

| Withheld w030 | VC3D inward | Scroll Layers |
|:---:|:---:|:---:|
| ![Reference fibers](evidence/wind4-surface-0.png) | ![VC3D fibers](evidence/wind4-surface-1.png) | ![Predicted fibers](evidence/wind4-surface-2.png) |
| ![Reference section](evidence/wind4-xy-0.png) | ![VC3D section](evidence/wind4-xy-1.png) | ![Predicted section](evidence/wind4-xy-2.png) |

*An example with a known target. Compare the bright flecks at upper right, then the path through the diagonal layers at Z 4357. This is the best of the twelve removals by two-voxel coverage. See also [the two full-winding losses to VC3D](recto/winding/panels.md#6--removed-winding-34--z-5098).*

**[Trace a partially present layer](recto/winding/regional.md)** · The global rule rejects w049–w051 of PHerc. 139. Selecting local regions improves the two-voxel F1 against the published part of w050 from 36.30% to 52.67% with the same local peak rule. It also creates proposals in 11 of 36 nominally adjacent pairs. [Check material beyond the partial surface in three CT scans](recto/winding/regional_scan.md).

## Correct a growing trace

| Registered reference | GrowPatch · 26.97 | Profile flow · 75.91 |
|:---:|:---:|:---:|
| ![Registered reference surface](evidence/flow1-surface-0.png) | ![GrowPatch surface](evidence/flow1-surface-1.png) | ![Profile flow surface](evidence/flow1-surface-2.png) |
| ![Registered reference at Z 4176](evidence/flow1-xy-0.png) | ![GrowPatch at Z 4176](evidence/flow1-xy-1.png) | ![Profile flow at Z 4176](evidence/flow1-xy-2.png) |

*PHerc. 139, winding 35. The amber line crosses a low-attenuation gap in the native XY slice at Z 4176. The green line follows the sheet more closely. Horizontal fibers reappear in the center of the corrected CT render. The upper right is still missing. This is the largest recovery in our [24 development regions](recto/flow/development.md), with geometric scores above the images.*

**[Reproduce this recovery in Python](recto/flow/README.md#try-the-winding-35-recovery)** · Anchored profile flow uses public M7 predictions and, when needed, raw CT. It handles complete rectangular additions on the fine PHerc. 139 grid. It needs no ink labels or reference solution. [On 30 additional areas](recto/flow/results.md) the mean score went from 71.99 to 73.88 and the missed-or-far rate from 19.43% to 15.28%. Close agreement within two voxels fell from 57.18% to 54.64%. Inspect both versions before accepting a change.

**For a VC3D before and after pair**, the browser and [Node.js tools](recto/native.md) provide a separate CT-only correction for a wider range of input shapes and scans. They use calibration or a persistent shift and do not run the Python flow solver.

**[Download the browser tool](https://raw.githubusercontent.com/andreaenea0/scroll-layers/main/examples/Scroll-Layers.zip)** · Extract the ZIP and open `Scroll-Layers.html` in Chrome or Edge. Try the real example or select your own two TIFXYZ folders. Inspect XY, XZ and YZ at the largest changes and download a separate review copy. [Walkthrough and privacy details](recto/desk/README.md).

In [20 new areas on four PHerc. 139 windings](recto/spatial.md), the persistent correction improved **19 of 20** GrowPatch extensions. The mean geometric score rose from **77.59 to 80.75**. A more conservative mode improved all 20 and averaged 79.96. We published the code, coordinates and scoring plan before evaluation.

On [44 public one-sided tests](recto/carry.md) on PHerc. 139, the persistent refit improved **41 of 44** GrowPatch scores, including all 31 long extensions. It raised the mean from **83.62 to 89.72**. The highest published SurfNet mean on these cases was 84.94. With each target point weighted equally, the refit scores **86.40** against **83.62** for the leading published variant by that measure.

| Registered reference | GrowPatch · 90.42 | Scroll Layers after GrowPatch · 97.03 |
|:---:|:---:|:---:|
| ![Reference detail](evidence/carry-long10-detail-0.png) | ![GrowPatch detail](evidence/carry-long10-detail-1.png) | ![Corrected detail](evidence/carry-long10-detail-2.png) |
| ![Reference at Z 4442](evidence/carry-long10-xy-0.png) | ![GrowPatch at Z 4442](evidence/carry-long10-xy-1.png) | ![Corrected at Z 4442](evidence/carry-long10-xy-2.png) |

*PHerc. 139, winding 57. Compare the horizontal fibers in the middle of the 4.18 mm detail. The second row shows the same XY slice where the three meshes cross it. Scores cover the full 15.2 mm square. [Inspect three large patches, including the hardest failure](recto/carry.md#three-152-mm-examples).*

The 44 trials cover 12 locations with some overlapping targets. Eighteen trials informed development. The [20 additional windows](recto/windows.md) exclude all upstream test locations. Both studies use a fine grid on the same scan. On [coarse FoldBridge traces across seven scrolls](recto/field.md#results) only 11 of 25 improved at two voxels. Inspect those proposals individually.

**What about ink?** On [24 labeled regions on five other PHerc. 139 windings](recto/reading.md), Reader V4 was effectively tied before and after the persistent refit. We used those failures to develop [profile flow](recto/flow/development.md). On that development set, mean ink average precision rose from 87.64 to 89.93, with 13 gains and 11 losses. The example above accounts for most of the increase. In [six further annotated areas](recto/flow/results.md#secondary-outcome-on-six-additional-annotated-areas), AP rose from 77.33 to 80.11 but only two areas improved. The largest gain has visible geometric distortion.

**[Try a small patch](recto/fixtures/README.md)** from a checkout. This replays the earlier calibration mode on winding 58, downloads about 64 MiB of public CT and checks the output coordinates against a published digest. The example improves from 71.02 to 96.14.

```sh
node recto/demo.cjs out/w058 --fetch
```

[Use your own VC3D snapshots](recto/native.md) · [Results and reproduction instructions](recto/carry.md) · [Data credits](DATA_SOURCES.md)

**[Start from a measured edge alone](recto/README.md)** · Without GrowPatch, the standalone CT solver follows a tight bend on PHerc. 211 with a score of **80.73 vs 48.65** for the best published alternative we found on that case. Its [28-case mean on PHerc. 139](recto/evidence.md) is 68.63. Use GrowPatch first there when available.

**[Work from a few marked curves](docs/transport.md)** · The Python tools trace a sheet from landmarks, flag regions for review and write surface and point data for VC3D.

**[Download the PHerc. 211 review (1.32 MB)](https://raw.githubusercontent.com/andreaenea0/scroll-layers/main/examples/PHerc0211.zip)** · **[VC3D store](https://raw.githubusercontent.com/andreaenea0/scroll-layers/main/examples/PHerc0211.vcobj)** · [Instructions and native checks](docs/review.md)  
Unzip and open `review.html` to compare two fits at five locations. It runs offline without an install. The archive includes the TIFXYZ and inspection points. The optional read-only store puts both into one file for the matching native project.

![PHerc0211, the same native CT sampled on the published mesh, a cubic interpolant and our fit](evidence/211-5s-detail.png)

![Intersections of all three surfaces with two matched XY planes on PHerc0211](evidence/211-5s-xy.png)

*PHerc0211, detail from a 5.52 cm² region. Five guide rows supplied 490 of 16,060 positions. The CT fit recovered 14,166 of 15,714 reference cells (90.15%) against 8,236 (52.41%) for cubic interpolation. Of the 15,339 proposed cells, 327 were at least eight voxels away. This is a development example with landmarks sampled from the published mesh.* [Full surface, matched views on other scrolls and reproduction](docs/spans.md) · [Data credits](DATA_SOURCES.md)

</details>

## Choose a starting point

| What you have | What to run | What to inspect |
|---|---|---|
| A provisional continuation on the same fine grid | [Refit the existing trace](recto/README.md#refit-a-provisional-extension) | Correct local drift using nearby layers in the CT. |
| An approved band at 5.07 voxel pitch on PHerc. 139 or 211 | [Extend a TIFXYZ](recto/README.md#start-from-a-traced-edge) | Compare a draft and a CT correction on the same scan. |
| A short rim or seven points with forward directions | [`trace`](docs/method.md) | A new strip up to 360 voxels wide and 240 deep. Add [`--fiber-check`](docs/fiber.md) to prune weak continuations. |
| Two or more corresponding curves | [`points` and `span`](docs/spans.md) | A connected sheet where possible, with optional review points. |
| A sparse grid of landmarks | [`draft --fit transport`](docs/transport.md) and [`revise`](docs/edits.md) | A draft with movable VC3D points. Check each highlighted region in adjacent XY slices. |
| A gap in a pitch-20 sheet and a scan | [`holes`](docs/holes.md) | Enclosed patches with local CT support. Known positions stay fixed. |
| An Inpaint fill, its original mesh and the CT | [`refit`](docs/refit.md) | Normal adjustments and a marker at each gap’s largest move. |
| Two overlapping traces of one sheet | [`transfer`](docs/transfer.md) | A proposed patch or corrections to an existing Inpaint fill. |
| A CT accept prediction as well as a fiber-checked trace | [`choose`](docs/choice.md) or [`check-edge`](docs/spot.md) | One intact proposal, optionally with a VC3D marker for inspection. |

Keep a separate review workspace. A smooth surface can cross to the next winding. Preserve the source and verify the continuation in CT before merging or tracing further. For native interchange see [point collections](docs/points.md) and [VC object stores](docs/vc3d.md). The optional CT accept comparison requires upstream code and weights.

<details>
<summary>Worked examples, interactive editing and earlier repair tests</summary>

## Try it on real CT

Use a Python 3.10+ environment with a C++17 compiler and Python development headers. Tested on Linux x86-64. The first example uses only the main dependencies.

```bash
git clone https://github.com/andreaenea0/scroll-layers.git
cd scroll-layers
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -e .
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest discover -s tests -p test_edge.py
```

This first check uses synthetic CT and works offline after installation. For LZW-compressed input install `python -m pip install -e '.[vc3d]'`. For the public scan, run the following command in the same shell.

```bash
python -m bench.example --fetch --cache cache --out output/first.tifxyz \
    --save-prompt example.json
```

This example fetches two small public evaluation files and 31 CT blocks (62 MiB of CT). It needs no reference mesh. On the tested build, PHerc1447 produced **347 quads, 398 vertices, 0.05144 cm²**. The first run includes download time. See [how to import a TIFXYZ](docs/review.md#inspect-in-vc3d) and use the exact PHerc1447 level-zero scan identified in `example.json`. Use the same cache and a new destination to require additional support from the local fiber texture.

```bash
scroll-layers trace --prompt example.json --cache cache \
    --fiber-check --out output/cautious.tifxyz
```

## Continue your own surface

Install `python -m pip install -e '.[zarr]'` for a local Zarr store. The example below takes row 58 and derives the growth direction from row 57. Adapt the indices to your segment. Use the same acquisition and orientation as the mesh.

```bash
scroll-layers trace --rim segment.tifxyz --side bottom --index 58 \
    --start 0 --stop 299 --offset 0 --volume scan.zarr \
    --out output/extension.tifxyz
```

- Select an unbroken interval on two lines. `--stop` is exclusive. `--offset` skips voxels of arc along the rim before the 360-voxel window. Sides refer to the grid. `top` and `bottom` take a row, `left` and `right` a column.
- Input is native uint8 CT in ZYX array order. Points and directions are XYZ. Local `.npy` arrays and Zarr level 0 work. For a supported public S3 URL add `--cache cache --fetch`. Without `--fetch` the reader stays offline. A named public scan needs a [matching acquisition](docs/method.md#match-the-ct-before-tracing). A local substitute must pass a cached block comparison or carry explicit operator confirmation.
- Open the new directory as a TIFXYZ surface. It contains `x.tif`, `y.tif`, `z.tif`, `mask.tif` and `meta.json`. Missing coordinates are −1. A local scan needs `--voxel-um` for physical area. Exit code 3 means no complete face survived and no surface was written.
- To inspect the input first, use `scroll-layers seed --rim segment.tifxyz --side bottom --index 58 --start 0 --stop 299 --out rim.json`. [Python interface, input constraints and method](docs/method.md).

## Build a patch and correct a marker

From the checkout, install the optional readers and analysis tools. Add the `vc3d` extra for LZW-compressed TIFF. Use a fresh output directory for each run.

```bash
python -m pip install -e '.[benchmark,zarr]'
python -m bench.click_example --cache cache --fetch --out output/clicks
```

Open `output/clicks/proposed.tifxyz` in the PHerc0800 acquisition named in `acquisition.txt`. The two curves in this example use 18 measured points. Load `review.json` in VC3D to inspect seven locations. For a fit that can take corrections, try the [editable example](docs/edits.md) or start with [49 landmarks on PHercParis4](docs/transport.md).

## How well does the surface follow the sheet?

We score geometry against published meshes. For a match, the reference location must be within four scan voxels of the prediction and the normal cosine must be at least 0.8. Coverage includes stops. The reverse check starts from proposed faces. A distant face is at least eight voxels from the reference. These tests cannot establish ink readability or the fraction of a scroll unrolled.

### From sparse landmarks

We fixed the transport solver and sampled CT before predicting **24 additional regions** on PHerc0172, PHerc1667 and PHercParis4. Each crop has 5,184 reference faces and a 7 × 7 grid of known positions. The compact screen allows certain small enclosed zero clusters. Use strict support by default on unfamiliar scans.

| Fit | Matched reference faces | Coverage |
|---|---:|---:|
| Natural cubic through the same points | 65,956 / 124,416 | 53.01% |
| Natural cubic with compact screen | 53,397 / 124,416 | 42.92% |
| **Transport with compact screen** | **76,050 / 124,416** | **61.13%** |

Transport gained coverage in 19 regions and lost it in five. The gain on PHerc0172 was 27.86 percentage points. On PHerc1667 coverage fell by 16.47 points. One region had zero-valued CT throughout the sampled profiles and the solver returned nothing. The proposed faces had 75.48% reverse agreement overall, with 8,522 of 100,898 distant. Corresponding landmarks came from the reference. Real placement errors can change the result.

[Study protocol and reproduction](docs/transport.md) · [PHerc0172](evidence/PHerc0172-B1.png) · [PHerc1667 failure](evidence/PHerc1667-B1.png) · [PHercParis4](evidence/PHercParis4-B1.png) · [Placement and scan sensitivity](docs/regions.md)

### From seven rim points

We tested 829 starts across 22 scrolls. The first 439 come from [CanadaApollo6](https://huggingface.co/CanadaApollo6/sheet-tracer-ct-accept/tree/36262f70820155b196e5c2cd3468923011e34201/eval). Another 216 are on 15 other scrolls. We then selected 174 spatially separated starts on previously studied scrolls. The figures below use our [CPU replay](comparisons/README.md) of CT accept. The authors' published scores differ. **Longer** selects the proposal with more complete central faces from CT accept and our fiber-checked tracer, breaking ties in favor of CT accept.

| Starts | CT accept coverage | Longer coverage | Reverse agreement, CT accept → Longer | Distant faces, CT accept → Longer |
|---|---:|---:|---:|---:|
| [439](docs/choice.md) | 42.68% | 57.16% | 93.76% → 94.16% | 188 / 29,963 → 229 / 42,001 |
| [216](docs/choice.md) | 41.54% | 54.33% | 96.42% → 95.97% | 25 / 13,216 → 49 / 18,449 |
| [174 new locations](docs/separated.md) | 40.97% | 58.52% | 94.67% → 90.93% | 17 / 11,458 → 66 / 16,588 |

Each scroll has equal weight. Reverse agreement averages over starts with central faces, so the active sets can differ. On the 145 shared active starts in the last cohort it went from 94.67% to 94.18%. **One PHerc0257 prediction contributed 49 of the 66 distant faces.** Longer needs review even when the gain is large. In a [simulation of one yes/no check](docs/spot.md) on each active proposal, setting aside the three rejected extensions reduced distant faces from 66 to 11, with 58.10% coverage. That discard rule was explored after scoring. Human decisions may differ.

For the stand-alone tracer on the first 439 starts, the [default](evidence/revised/default-summary.md) yields 58.68% coverage and 91.59% reverse agreement. The [fiber screen](evidence/revised/fiber-summary.md) yields 49.48% and 95.99%, leaving 39 more starts empty. Median default compute time was 1.74 CPU seconds per start excluding input. See [rerun instructions](docs/replay.md), [earlier matched CT views](docs/benchmark.md), [manually labeled sheet IDs](validation/README.md) and [two-curve check](edge_trial/README.md).

### Inside gaps

[Refitting the standard Inpaint output in CT](docs/refit.md) reduced mean absolute normal error from 1.969 to 1.766 voxels over 48,918 withheld positions on PHerc.9B, PHerc0139, PHerc0800 and PHerc1447. It improved 163 of 242 gaps and worsened 56, leaving 23 unchanged. Errors above eight voxels fell from 1,524 to 1,265, including 84 new ones. On a fifth scroll, PHerc0814, this version worsened the mean from 0.982 to 0.988. The optional support-weighted correction reached 0.961 there.

[First gap on each of four scans](evidence/refit-first.png) · [Largest gain and largest loss](evidence/refit-extremes.png) · [Example using a real fill](docs/refit.md#start-with-pherc0800)

On **14 additional PHerc.9B gaps** with a second trace available, the mean absolute normal error over 1,786 removed positions was 1.249 voxels with standard Inpaint, 0.915 with full donor projection, 0.940 with damped transfer and **0.506** with Scroll Layers. Errors over four voxels fell from 94 to 15 relative to Inpaint, including two new errors. These are artificial gaps. An automatic search across a wider collection found suitable donors for just 27 of 242 gaps, all on PHerc.9B.

[Matched native CT and XY sections](evidence/PHerc0009B-transfer.png) · [Transfer method, comparison sources and limitations](docs/transfer.md) · [Repairs without a second trace](docs/holes.md)

A [native VC3D comparison on PHerc0500P2 and PHerc0814](docs/paired.md) covers another 141 artificial gaps. The combined correction lowered mean error from 5.479 to 3.175 voxels and improved 119 gaps, with one regression, starting from [Inpaint without normal grids](docs/paired.md#correction-22-december-2026). With the published grids Inpaint alone reaches 3.793, and the combined correction beats it on only 78 of 141 gaps. A smooth baseline reached 2.433 voxels. Counted against Inpaint without grids, it introduced 753 new errors over eight voxels, the correction 30. An exploratory rerun starting from the smooth baseline reached 1.406. [See the same gaps in CT, with both controls](evidence/paired-first.png).

</details>

## Reuse

The original software is [MIT licensed](LICENSE). The scans, evaluation data, numerical derivatives and figures have [separate attribution and noncommercial terms](DATA_SOURCES.md). This is an independent contribution to the [Vesuvius Challenge](https://scrollprize.org/). Thanks to the scan and annotation teams, the developers of Villa, ATLAS-15k and VC3D, CanadaApollo6, Alex Thimonier, daskaersan and EconLearn for the public inputs and comparisons.
