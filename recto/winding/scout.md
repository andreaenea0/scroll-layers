# Scout for places to inspect on a partly read page

[Results on both pages](scout-results.md) · At the planned 20% budget Scout and the strict-shape ranking tied on center hits in both primary tests.

A reader has a flattened page, two opposed ink predictions and boxes around places already inspected. **Scout** proposes disjoint windows elsewhere and exports their centers to the original scan for review in VC3D. A window is a place to look. A high score is not a transcription or a probability of finding a letter.

[Try a search without guides and export windows for Rapido Focus on PHerc. 343](scout-343.md)

## Use your own data

Make a local NPZ with three aligned arrays in the same orientation as your mesh canvas. The two ink maps are uint8, from 0 to 255. Use a valid mask for places where both predictions have support. Supply visited regions as half-open `y0,x0,y1,x1` rows, no header.

```python
import numpy as np
np.savez("page.npz", forward=a, reverse=b, valid=mask.astype(bool))
```

```sh
python3 -m recto.winding.scout page.npz visits --visited visited.csv \
    --surface page.tifxyz --side 384 --limit 20
```

Use a new output directory. [Scout](scout.py) writes `visits.csv` with the proposed bounds in the same canvas. With a matching surface, it also writes `visits.json` in the VC3D point collections format. Load those points with the original scan. Omit `--surface` for image coordinates alone. Omit `--visited` to scout a page without guides. Keep readings and results private when applicable. Check scale, origin, flips and rotation yourself. An image can have the correct dimensions and the wrong orientation.

### Start with a surface and a CT

Use the [Ink Cube environment and pinned Argus v3 weights](ink-cube.md#quick-check-on-pherc-841). Use a surface with `x.tif`, `y.tif`, `z.tif` and `meta.json` including the scale. In the [HercuLabels convention](https://github.com/dreamskid/herculabels/blob/1c47fd1b201c2b700a585dd660bae8adbadf8779/herculabel/canvas.py#L74-L90), the output spans the first through the last grid point. A scale of 0.2 gives five native intervals per mesh edge. These commands create two new files.

```sh
python3 -m recto.winding.folio_volume local.zarr page.tifxyz slab.npy
python3 -m recto.winding.scout_read slab.npy page.npz --weights cache/argus-v3.pth --fetch-weights
```

[Sample 18 aligned CT planes](folio_volume.py) at half-voxel offsets from +8.5 to −8.5. We interpolate the points and vertex normals bilinearly and the native CT trilinearly. Reject locations adjacent to missing vertices. Use `--axis-xy X Y` if known, otherwise the scan center selects the overall normal sign. [Read each direction](scout_read.py) with the same Argus weights on 256 × 256 tiles, stride 160 and Hann blending. The reverse view flips columns and depth together. Pixels lacking any of the 18 samples stay masked. Keep enough local storage for 18 bytes per canvas pixel.

### How windows are chosen

The side with higher mean score in the visited areas supplies the main map. With no valid guides we use the whole valid area. Suppress scores that also appear when reading from the opposite side. Cap the contribution of very dense ink neighborhoods so a single dark stain is less likely to win. Score each remaining window by the signal near its center and over the full window. Give a modest boost to continuation of the line spacing estimated from visited boxes and to nearby material. This assumes horizontal writing at roughly consistent spacing. A bent line or a different hand can break the assumption. The score uses no letter identities or language model.

## Fixed PHerc. 846B test

[David de Meij's new WSM v3 surface and boxes](https://github.com/daviddemeij/pherc0846b-wsmv3-herculabels/tree/537e19ab9586906bb44f9ac8c700082f15c91a6b) provide a retrospective search problem. See the [license and provenance](https://github.com/daviddemeij/pherc0846b-wsmv3-herculabels/blob/537e19ab9586906bb44f9ac8c700082f15c91a6b/README.md#licence--provenance). The surface covers a previously selected area of interest. We know the counts, source categories, previous work on this area and guide size distribution. CT acquisition has started. This test precedes scoring the page. We used synthetic arrays to check registration, ranking and counting.

- Use the 26 boxes without a preliminary note as guides. This includes the First Letters regions credited to Brian Koenders and the Vesuvius team and the six independently verified entries credited to David de Meij and Vincent Lemonnier. Exclude all 41 preliminary boxes from prediction. Evaluate on all 22 marked **sure** among them, then all 41 including the uncertain ones. All 22 were traced using Studio maps. Two uncertain examples were traced using Reader v3. Argus and Reader have related development histories. The preliminary boxes await papyrologist review. Unmarked material is not a negative label.
- Use the new pure-CT WSM v3 surface at its published scale with the open PHerc. 846B volume `20250804142305-9.362um-1.2m-113keV-masked.zarr/0`. Use the default axis choice and both Argus directions. Apply the same frozen preprocessing and mask to all candidate centers. Our local run streams only the needed raw 128³ blocks.
- Use **384 × 384** canvas windows at 32-pixel steps. Centers must be valid and outside the 26 guide rectangles. At least half the area must be valid and unvisited. Take highest scores greedily without overlap, resolving ties by canvas order. Charge the whole window even for pixels outside the valid unvisited area. Limit the number to the whole windows that fit 5%, 10%, 20% and 40% of the remaining valid pixel count. These are area budgets, not measurements of reader time.
- **Primary test.** At 20%, count how many of the 22 centers fall within a selected window. Require strictly more than each control. Keep every held-out center in the denominator even if it is ineligible. Also report how often at least half the box fits in a single window.
- Compare to distance to the nearest visited box, mean main-direction ink score with visited and unsupported pixels set to zero, and the **strict shapes** from [cabbry's First Letters field notes](https://github.com/cabbry/first-letters-field-notes/tree/f5b4f207bb4e658c7b5bbfb57aa7419abf38ddfd). Run their original whole-page Argus triage, no optional scan veto. Count strict shape centers in the unvisited area per proposed window and break ties with the ink mean. Window ranking is our adaptation. Their original test chooses a 4 cm² square and evaluates an entire reading.

### Replay the search

Obtain the two linked repositories at the pinned revisions. Set `ws` to the root of the WSM checkout and `flfn` to the root of the First Letters field notes checkout. Follow their respective terms. For the two CT commands above use `page.tifxyz` in the sense of the actual directory below.

```sh
mesh="$ws/2d/9.36um/PHerc0846B/pherc0846b_wsmv3_hand/pherc0846b-koenders-b03-wsmv3/surface"
python3 -m recto.winding.folio_volume local.zarr "$mesh" slab.npy
python3 -m recto.winding.scout_read slab.npy page.npz --weights cache/argus-v3.pth
PYTHONPATH="$flfn:$PYTHONPATH" python3 -m recto.winding.scout_846 \
    page.npz "$ws/boxes.json" --guides visited.csv
python3 -m recto.winding.scout page.npz visits --surface "$mesh" --visited visited.csv
```

[Evaluator](scout_846.py) · [WSM checksums](https://github.com/daviddemeij/pherc0846b-wsmv3-herculabels/blob/537e19ab9586906bb44f9ac8c700082f15c91a6b/SHA256SUMS.txt) · [Open data and terms](../../DATA_SOURCES.md). Credit to the Vesuvius Challenge and data contributors. The WSM data and open CT are used under CC BY-NC 4.0. No new reading is claimed or distributed.
