# Scroll Layers · find ink in raw CT and follow the sheet

An annotator can now open a region of a scroll in VC3D with **3D ink scores and up to three editable surface proposals**, starting from the CT alone. The difficult decision is which sheet carries a stroke. The scores stay attached to the original voxels while the annotator changes the surface. If a sheet is already known, a few marks can constrain one continuous grid across several crops.

[Run PHerc. 841](recto/winding/hunt-demo.md) · [Open your own Zarr](recto/winding/ink-hunt.md#local-use) · [Use an existing set of marks](recto/winding/ink-tie.md#local-use) · [Return edits to the scan](recto/winding/ink-store.md#return-a-saved-edit-to-the-original-scan)

**[Can ink help choose the right winding?](recto/winding/ink-window.md)** Given a corridor of overlapping CT boxes, the program fits 21 surfaces and ranks the ink maps before a tracer chooses a layer. On PHerc. 9B, 500P2 and 841 it selected the grid reaching the most annotated ink each time. Mean ink coverage rose from **38.56% to 91.76%** when ink contrast entered the ranking. The box locations came from the annotated regions, a strong hint. 500P2 and 841 also used M7. Another winding can win in a less guided search.

**[Does it preserve letter shapes?](recto/winding/ink-signs-results.md)** A classifier trained on photographs of other papyri assigned two known identities to the right boxes in **206/229 pairs** from five scrolls. Its first choice among 24 letters was correct in **20/52** boxes. Ink Cube took raw CT alone. The evaluator sampled the field at published surfaces, boxes and orientations. This tests known signs only.

[Stroke-level check on PHerc. 846B](recto/winding/ribbon-strokes.md) · [Other known signs](recto/winding/ribbon-ordinal.md) · [Large-volume comparison on PHerc. 172](recto/winding/line-lattice.md#result-at-910-cubes)

## Try a real crop

**[No exact point on the layer](recto/winding/ink-box.md#try-the-coarse-search).** After [CPU setup](recto/winding/hunt-demo.md#install), this example requests a single 448³ CT box. The search takes several minutes. This is a harder input than the 3 corridors above.

```sh
python3 -m recto.winding.ink_box PHerc0009B review9 --cell 125 64 62 --cache cache --fetch
```

Open `review9/choices/choice-1.tifxyz` over the scan in VC3D. Check adjacent slices near the edges. Review `ink-1.tif` only inside `valid-1.tif`. If it follows a different sheet, [choose another with a click](recto/winding/ink-choose.md#pick-a-different-sheet-locally) using the saved proposals. For a narrow corridor on your own volume, [supply a list of CT boxes](recto/winding/ink-window.md#try-a-local-volume).

**[One click on a sheet → curved ink view](recto/winding/ink-loupe.md).** Copy the CT URL and XYZ from VC3D. In 18 seconds on one CPU reader thread with cached data, Ink Loupe made an ink map, an 18-plane CT stack and a 12,769-point editable surface. On [eight clicks on PHerc. 211](recto/winding/loupe-211.md), 80.01% of nearby reference samples lay within four voxels of the curved grid against 29.78% for the tangent plane. Check edges carefully. The worst site had a 95th percentile error of 50 voxels.

**[Trace a larger patch from a single XYZ point](recto/winding/ink-phase.md).** [Paste a scan URL and XYZ](recto/winding/ink-phase.md#open-a-patch-from-a-vc3d-scan-url) to fetch the local CT, registered M7 blocks and Reader V4. The example runs on CPU and also works offline after the first download. Use the connected TIFXYZ to inspect the proposed face between adjacent layers. [In the transfer check on PHerc. 841](recto/winding/ink-phase-results.md) the method reached 92.40% of labelled ink within four voxels, versus 77.84% from the initial grid. [Read the exported stack with V3](recto/winding/read-one.md#read-a-saved-patch). [Eight of 80 subsequent trials](recto/winding/ink-cycle.md#results-at-16-other-locations) still missed most of the intended surface without a warning.

**[Render an edited TIFXYZ for a reader](recto/winding/render-compat.md#render-a-sheet-for-a-zarr-reader).** Export one region directly to OME-Zarr. On [19 further PHerc. 211 crops](recto/winding/render-compat.md#results-on-all-19-further-crops) the Python sampler matched **99.6405%** of 34,865,152 published CT values exactly, with a maximum difference of one intensity level. VC3D adbc99a matched 21.70% at defaults and 36.39% with linear sampling. This measures compatibility with one historical stack. New render conventions can be appropriate for other readers.

**With a mark, no installation.** [Open Point Patch](recto/winding/point-web.md#trace-from-a-vc3d-focus) and choose **PHerc. 841 → Download & trace**. You can also paste a public VC3D scan URL and Focus XYZ. The browser reads up to 16 MiB of uncompressed CT blocks, compares two paths and saves a TIFXYZ in the original scan coordinates.

**[Paste a VC3D Focus](recto/winding/ink-focus.md)** to search a new region. Copy its public scan URL and XYZ. You get native-coordinate TIFXYZ files and a 3D score overlay. On 841 and 1447 the new Linux importer opened six grids for editing and preserved all **112,340** valid positions on re-export. Only the local CT blocks are needed.

**Without any marks, search for ink.**

After [installing the CPU dependencies](recto/winding/hunt-demo.md#install), run this command from the repository root.

```sh
python3 -m recto.winding.hunt_demo trial --cache cache --fetch
```

This checks the inputs, scores a native 256³ crop and writes TIFXYZ grids. Add [`--appimage "$app"`](recto/winding/hunt-demo.md#run-one-of-these) to open the editable Linux project. In XY, follow the proposed face across the bright response and check adjacent slices before extending. Inspect a second candidate if the first crosses a gap. Use [point-guided tracing](recto/winding/point-web.md) when you can identify the face yourself.

**What ran.** The pinned VC3D executable [opened all three proposals](recto/winding/hunt-demo.md#reproduction-check) and showed intersections in all three views. The offscreen check took 205 seconds with cached inputs and a single CPU reader thread. A [controlled edit](recto/winding/ink-store.md#saved-edit-test-on-pherc-841) moved 81 vertices and removed 15. All 20,833 surviving vertices returned to the original scan with exactly the edited coordinates plus the crop origin. These are software checks. Human tracing time and reading accuracy remain unmeasured.

## Can it locate ink before a surface exists?

[Ink Cube](recto/winding/ink-panels.md) integrates local CT gradients into a depth coordinate. It samples a family of curved sheets, runs a frozen reader from both sides, then puts the scores back into the original cube. Overlapping cubes can be [blended over a larger volume](recto/winding/ink-region.md). The detector uses existing weights and needs no axis, mesh, mark or global position. The evaluator uses known surfaces to measure the predictions.

On [HTC682’s public panels](https://github.com/HTC682/ink-in-3d/blob/e6c80d47f83d19d056ad8aad7da31a146c3afa03/CHECKS.md#native-ink-measurement), we scored **all 526,496 labelled cells**, including 136,910 positives. Each scroll gets equal weight in the mean. Higher average precision (AP) is better.

| PHerc. | Ink in 3D plain | Ink in 3D contrast | Ink Cube · same V4 | Argus v3 | Reader V3 | Argus with face selection | Reader V3 with face selection |
|---|---:|---:|---:|---:|---:|---:|---:|
| 841 | 0.45478 | 0.47793 | 0.51111 | 0.65486 | 0.65291 | **0.71401** | 0.69918 |
| 500P2 | 0.70185 | 0.68428 | 0.69701 | **0.78306** | 0.72682 | 0.76804 | 0.71538 |
| 9B | 0.43352 | 0.43139 | 0.43048 | 0.38893 | 0.49732 | 0.59802 | **0.70931** |
| Mean | 0.53005 | 0.53120 | 0.54620 | 0.60895 | 0.62568 | 0.69336 | **0.70795** |

With [the same V4 checkpoint](recto/winding/ink-panels-v4-results.md) we gain 1.50 AP points over contrast. V4 still trails plain on 500P2 and both supplied variants on 9B. With [Reader V3](recto/winding/ink-panels-v3-results.md), Ink Cube exceeds both on every panel. This includes a change of checkpoint.

**[Choosing which side to read](recto/winding/ink-face-panels.md)** raises mean AP with either frozen reader. Both gain on 841 and 9B and lose on 500P2. Across pairs four grid steps apart, Argus with face selection scores **84.18%** versus 75.60% for plain. On 9B the Reader V3 AP gain comes with a loss when comparing ink against blanks in the same CT section, **90.49% → 88.27%**. Position alone can rank the 9B panel remarkably well.

The following images show every scored location. From left to right, the published reference, Ink in 3D contrast and Ink Cube with Argus v3. Blue indicates unscored cells. The references include model-assisted labels.

### PHerc. 841

![PHerc. 841, reference and both raw CT predictions](recto/winding/panels/PHerc0841.png)

### PHerc. 500P2

![PHerc. 500P2, reference and both raw CT predictions](recto/winding/panels/PHerc0500P2.png)

### PHerc. 9B

![PHerc. 9B, where ordinary Argus lost](recto/winding/panels/PHerc0009B.png)

[Full results and score files](recto/winding/ink-panels-results.md) · [Recreate the panels](recto/winding/panel-board.md) · [Short-range pairs and positional bias](recto/winding/ink-panel-pairs.md). CT and reference data from Angelotti et al. / Vesuvius Challenge and HTC682. Scroll Layers added predictions and comparisons. [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/).

**Additional 9B test.** On [74 different OneSheet sites](recto/winding/ink-9b-results.md), Argus reached mean within-site AP **0.47757** versus 0.27258 and 0.23905 for the official STOS teacher in 128³ and 256³ contexts. Argus won 55 and 58 sites respectively. The references are Reader v2 pseudo-labels from a public training kit. These sites do not resolve the HTC682 loss. [Face selection on these 74 sites](recto/winding/ink-9b-face.md#results) hurt Reader V3, with mean AP 0.41946 against 0.43545.

**Reader V3 on [39 Recto cubes](recto/winding/ink-recto39-results.md).** We missed the primary threshold, 0.83706 against 0.83904 interior peak AUROC. Center-only AUROC was higher, 0.84357 against 0.78393, with more signal remaining at displaced depths. The direction follow-up reached 0.84343 on the interior peak but won only 18/37 mixed cubes against Recto.

## From a field of scores to known writing

**[A 4,800-pixel strip on PHerc. 172](recto/winding/line-lattice.md#result-at-910-cubes).** With 910 raw CT crops and Reader V3, correlations with the November TimeSformer map reached **0.78508** for mean ±3 and **0.78172** for max ±2. The corresponding [published targets](https://github.com/yuichi916/vesuvius-ink3d/blob/770107e72c785aa202f92a31e0ed4d9a7c7f85fc/RESULTS.md#pherc0172--a-line-of-text-from-ct-crops-alone) were 0.783 and 0.772. Both July comparisons passed as well. This is a comparison across reports. The exact reference version and 158-site mask difference are unresolved. We used the public mesh to schedule crops and evaluate the result. The predictor received raw CT. The correlations measure agreement with another model after smoothing.

**[Five simulated marks between lines on PHerc. 846B](recto/winding/ribbon-ordinal.md#fixed-downstream-question).** After fitting a continuous grid with CT and M7, the evaluator projected known sign centers onto the resulting chart. An independent classifier used fixed-size square windows, with complete support in all three views.

| Lines | Within 4 voxels | Correct assignments | −12 / +12 controls | First out of 24 |
|---|---:|---:|---:|---:|
| 2 and 3, development | 89.43% | 94/106 | 44 / 53 | 3/16 |
| 6 and 7, transfer | 60.14% | 78/97 | 54 / 60 | 4/15 |

The second rectangle passed its known-center test but missed the 70% geometry target. [Given only line endpoints and occupied slots](recto/winding/ribbon-bracket.md#transfer-result), the joint order on the lower rectangle scored in the best 0.84% of 50.8 million permutations of the supplied signs. Line 7 alone and the interior check failed. The published identities were already known and annotation involved other ink models. These results do not establish an independent reading.

## Which sheet should the annotator follow?

- **No marks.** On [55 selected crops](recto/winding/ink-hunt-results.md), up to three proposals reached 45.56% of labelled ink within four voxels, against 34.01% for the strongest control. On [12 PHerc. 139 crops](recto/winding/ink-hunt-139-results.md) we lost 44.25% to 45.69%. The [first choice can miss the intended sheet entirely](recto/winding/ink-first-results.md). Treat the grids as options for inspection.
- **One mark.** On [Zeel Patel’s second group of 27 crops](recto/winding/point-patch-results.md), 7,057 of 13,697 distant cells passed the geometry test versus 4,942 for One Point joint. Requiring [a connected path of passing cells back to the mark](recto/winding/point-paths.md#results) left **6,546 versus 3,897**. A cell passes when all nine probes are supported and within two voxels of labelled material, and each edge is at most six voxels long. [Try the local browser tool](recto/winding/point-web.md).
- **One mark per panel.** [The connected grid](recto/winding/ink-phase-results.md) reached **120,010 of 135,310 ink sites** within four voxels versus 65,637 from the initial one-mark grids. The new method uses M7 as well as CT on 500P2 and 841 and CT alone on 9B. It beat the three-mark method on mean ink coverage and connected area but missed on adjusted average precision with V4, 0.55106 versus 0.65248. [Reading the same one-mark surfaces with V3](recto/winding/read-one.md) raised adjusted AP from 0.58294 with equal weights to **0.71272** with the face rule, and the fraction of correct four-step ink / blank pairs from 76.37% to **79.40%** including missed endpoints. Most of the AP improvement came from 9B. [With the same reader throughout](recto/winding/read-one.md#result-with-v3-face-held-fixed), the six-mark grid still leads on adjusted AP (0.74699), while the one-mark correction leads on eligible pairs (79.40% vs 72.54%).
- **Where to click next.** On [36 crops from three scrolls](recto/winding/ink-steer-results.md), a simulated second click chosen by disagreement raised coverage within four voxels from 73.59% to **82.55%**. The identical correction at a random candidate reached 76.89%. Corrections could be applied in 18 crops and made coverage worse in five. [Inspect or correct a proposal in VC3D](recto/winding/ink-steer-results.md#try-it-in-vc3d).
- **Six marks.** With six simulated marks on each of the same three scrolls, [direct interpolation, Ink Tie and the optional CT refinement](recto/winding/ink-slope-results.md) reached **37.74%, 77.27% and 88.60%** of labelled ink within four voxels. The mean largest connected area of correctly covered reference quads was **2.872, 7.497 and 11.002 mm²**. Most of the refinement gain came from 500P2. On 9B the adjusted ranking score fell. These tests use different denominators. The simulated points and tile footprint come from known geometry.

[Compare visible fibers and XY intersections](README.md#inspect-the-material) for a separate automatic surface method on PHerc. 1447, including a loss to HoloLock. For a winding that spans more than a full turn, [Turn Axis](recto/winding/turn-axis.md) uses two endpoints and the turn count. On PHerc. 211 it reached 80% coverage within four voxels on 28 of 36 additional placements versus 3 with Turn Pair. The repeated trials cover one strip in a reference-informed scan window. [Both two-mark methods failed on PHerc. 343](recto/winding/turn-axis-343.md#transfer-result).

## Independent scoring code

[Loganspitler’s depth scorer](recto/winding/ink-depth-results.md) tested 60,213 positions on three overlapping PHerc. 841 meshes. The centered maximum over ±4 voxels gave mean AUROC **0.85724** with Argus. At about 0.19 mm, ink outranked paired blank locations 81.48% of the time against 62.66% for the strongest of seven reference settings. Displaced slabs still carried signal. With [the same Reader V3 checkpoint as ViewsEngineer](recto/winding/ink-depth-v3-results.md), the centered AUROC was 0.85371 versus their reported 0.8257. That comparison is across reports.

The tests measure agreement with annotations and known surfaces. No new reading is claimed. [Data, model and software credits](DATA_SOURCES.md) · [Original code under MIT](LICENSE) · [All methods](README.md)
