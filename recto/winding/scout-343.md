# Where to look on PHerc. 343 without a guide

[Results on both pages](scout-results.md) · At the planned 20% budget Scout and the strict-shape ranking tied on center hits in both primary tests.

[Scout](scout.md) can hand a reader windows to check with [nerln's Rapido Focus](https://github.com/nerln/rapido/blob/cb52f40cc8d666db0f8efe3a3fde43d17b756fa5/mesh/FOCUS.md) on a registered mesh. Focus supports 20 pixels per mesh cell. Its trial requests known windows. This experiment asks a different question. Given the joined surface without any location hints, can a fixed scorer prioritize those places?

## Frozen evaluation

This is a retrospective case study. The [surface](https://github.com/Nieuwlaar/pherc343-first-letters/tree/e8370f1f88a211166056df62ea6fcfffe4a1063e/outputs) was selected and joined for a First Letters entry. We know the extent, the number of sites and the coordinate conventions. We have checked the argument format and used synthetic data. This plan precedes the scores for this surface and for the [separate WSM search](scout.md#fixed-pherc-846b-test).

- Use the public joined grid at scale 0.05, PHerc. 343 volume `20250521140437-8.640um-1.2m-116keV-masked.zarr/0`, and the two frozen Argus v3 directions. No guide boxes. Use the existing [Scout ranking](https://github.com/andreaenea0/scroll-layers/blob/91da29e83088a9af7f0c7d93857d7b6ef509d7fa/recto/winding/scout.py) with default 384² windows, 32-pixel steps, valid centers, at least half the area valid, no overlap, whole-window charging.
- Compute all rankings before opening the [18 published boxes](https://github.com/Nieuwlaar/pherc343-first-letters/blob/e8370f1f88a211166056df62ea6fcfffe4a1063e/inputs/concat_w047-w048_R5B2_z9500-11000_letter_boxes.json) in the evaluator. Include all 18 centers in the denominator even if they are outside the valid mask. Count a hit when a half-open review window contains the center. Also count boxes with at least half their area in one window.
- **Primary test.** At 20% of valid pixel area, require more center hits than both the main-direction intensity mean and the strict-shape control from [First Letters field notes](https://github.com/cabbry/first-letters-field-notes/tree/f5b4f207bb4e658c7b5bbfb57aa7419abf38ddfd) with 8.64 µm pitch, as adapted for [the WSM test](scout.md#fixed-pherc-846b-test). Also report 5%, 10%, 40% and 250 random window rankings. These are inspection budgets. Making the whole-page predictions still costs compute. An unlabelled region may contain writing.
- Use the authors' raw XY boxes directly. The published mesh raster is 2560 × 6720. Our grid spans nodes 0 through 127 and 0 through 335 at 20 pixels per edge, or 2541 × 6701, starting at the same origin. It excludes the trailing padding. [Focus](https://github.com/nerln/rapido/blob/cb52f40cc8d666db0f8efe3a3fde43d17b756fa5/mesh/mesh_render.cpp) samples half a pixel into each raster cell. Report sensitivity to ±0.5-pixel shifts per axis. The larger uncertainty is the source placement of the boxes across the join. Pixel agreement does not independently verify each annotation.

## Run

Follow the [setup for both directions](scout.md#start-with-a-surface-and-a-ct). Set `ws` to the [PHerc. 343 checkout](https://github.com/Nieuwlaar/pherc343-first-letters/tree/e8370f1f88a211166056df62ea6fcfffe4a1063e) and `flfn` to the field notes checkout at the pinned revisions. Use a local Zarr and verified weights.

```sh
key=concat_w047-w048_R5B2_z9500-11000
mesh="$ws/outputs/$key.tifxyz"
python3 -m recto.winding.folio_volume local.zarr "$mesh" slab.npy
python3 -m recto.winding.scout_read slab.npy page.npz --weights cache/argus-v3.pth
PYTHONPATH="$flfn:$PYTHONPATH" python3 -m recto.winding.scout_343 \
    page.npz "$ws/inputs/${key}_letter_boxes.json"
python3 -m recto.winding.scout page.npz visits --surface "$mesh" --focus
```

[Evaluator](scout_343.py) · [Scout code](scout.py)

## Open the same windows with a second reader

`--focus` creates `visits/focus.txt` in addition to the CSV and VC3D points. Each line contains a repeated `--window X Y W H` option for Focus. Use the same unflipped TIFXYZ. The adapter checks scale and window size. The native-pixel box at the first public site's rounded center, with side 640, reproduces the example arguments `--window 4897 549 640 640`. This checks the coordinate conversion only.

After [building Focus](https://github.com/nerln/rapido/blob/cb52f40cc8d666db0f8efe3a3fde43d17b756fa5/mesh/FOCUS.md), set `rapido` to its repository and use the Focus environment. This example plans only the first three windows. `mesh` and `rapido` should be absolute paths.

```sh
ct=https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0343/volumes/20250521140437-8.640um-1.2m-116keV-masked.zarr/0
head -n 3 visits/focus.txt | PYTHONPATH="$rapido" xargs python3 \
    "$rapido/mesh/focus_app.py" "$mesh" "$ct" --device cpu --cache focus-cache --plan
```

Check the proposed bytes before rendering. For Reader V3 replace `--plan` with `--checkpoint reader-v3.pth --out check`. The two readers, sampling rules and material masks differ. The measurements above are defined on Argus. Focus is optional.

[Data attribution](../../DATA_SOURCES.md) · [Mesh terms](https://github.com/Nieuwlaar/pherc343-first-letters/blob/e8370f1f88a211166056df62ea6fcfffe4a1063e/README.md#licence). Credit Angelotti et al., *Vesuvius Challenge – CT Scans of Herculaneum Papyri*, the Vesuvius Challenge, Nieuwlaar for the joined surface and boxes, ruiconte for Argus v3, cabbry for the strict-shape rule, and nerln for Focus. The open CT and derived measurements are [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). Changes include interpolation, paired reading, area ranking and coordinate conversion. No transcription is made.
