# Ink Loupe · from one point to a curved view

Place the Focus **on a sheet** in VC3D. Copy the scan URL and XYZ. Ink Loupe uses that point to fit a patch of papyrus, render its CT layers and run a frozen ink detector. You get a 2D ink map, the underlying intensity stack and an editable TIFXYZ at the original 3D location. You do not need an existing mesh, box or tangent directions.

Use this to check whether a proposed face is worth following. A stroke-like signal can come from an adjacent sheet. Inspect the ordinary CT and at least one cross-section before extending. The program supplies no letter guesses or transcription.

## Try PHerc. 211

Follow the [CPU installation](hunt-demo.md#install) from the root of this repository, then run

```sh
python3 -m pip install Pillow opencv-python-headless
python3 -m recto.winding.test_loupe
url='https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0211/volumes/20250821151803-9.362um-1.2m-113keV-masked.zarr'
python3 -m recto.winding.ink_loupe "$url" trial-211 \
    --xyz '3440,3282,8928' --threads 1 --cache cache --fetch --project
```

Open `trial-211/ink.png` for the scores, `stack.tif` in a stack viewer to check the substrate and `patch.tifxyz` in the same scan for the editable surface. With `--project`, use [VC3D on Linux](ink-focus.md) to edit the patch even if you have no other part of the scroll. Set `app` to the extracted AppRun as in that guide.

```sh
python3 -m recto.winding.ink_focus_view trial-211 review-211 --appimage "$app"
```

Close the project first and add `--reopen` to restore it later. The local CT is sparse. Unfetched blocks appear black. Omit `--project` to avoid duplicating the CT blocks when you only need the output files. Use a new output directory. With a populated cache the command can run offline without `--fetch`. Use `--max-mib 256` to cap additional decoded CT at 256 MiB, excluding the model, code and output. Reuse an existing decoded scan cache with `--ct-cache`. Raw Zarr directories have a different layout.

## What was tested

The example uses a rounded point on the published PHerc. 211 mesh, as a simulated click. Only that point and the public scan enter the fit. In one CPU run with cached inputs, the command took **18.1 s** including exports. It used 81 native blocks (162 MiB) and two Argus v3 evaluations. In the 113 × 113 grid the center lay 0.016 voxel from the mark. VC3D at [adbc99a](https://github.com/ScrollPrize/villa/tree/adbc99aab32a9b3c960b4da54c25d2ccc8247433) imported the editable grid, re-exported **all 12,769 positions unchanged**, showed intersections in three views and restored the exact Focus on reopening. These are offscreen software checks. No human evaluation or new reading is implied.

In a [separate geometry check on eight points](loupe-211.md) on this same strip, 80.01% of nearby reference positions were within four voxels of the grid, against 29.78% for a tangent plane. One site showed large errors away from the click.

## Choose a point

- Use the public L0 acquisition URL with the correct native pitch. With a coarser working grid use [the level convention](ink-focus.md) or `--level L`. The point is scaled to L0 and rounded to the nearest integer before fitting.
- The view spans **448 × 448 native voxels** by default. Change `--side` to any multiple of eight between 64 and 800. Try a smaller field near bends, tears or acquisition boundaries. More than one face can have a high score.
- Down defaults to decreasing Z. Use `--down-z 1` for the opposite page orientation. The code estimates the local normal in a 49³ neighborhood and chooses the sign that faces the scan center. Use `--outward` to switch the face convention. Both depth directions are evaluated in either case. The normal sign estimated from the scan center can be wrong.
- If the Focus is somewhere in the volume and the sheet is unknown, [search the raw cube](ink-focus.md) first. If you have more than one reliable point, use [Ink Slope](ink-slope-results.md).

## Output coordinates

The [point solver](patch_point.py) estimates two directions from the CT. The [curved fit](axes_patch.py) matches normal profiles, integrates their relative shifts and reduces foreshortening. [Rendering](patch_reader.py) extends the field of view to give the reader context and averages two opposing predictions. The model sees only the reprojected local intensity stack. Neither a full-page ink map nor any reference surface enters the estimation.

The square image has a pixel per native voxel in its own chart. At the default size the Focus lies between the four central pixels. For a zero-based ink pixel at column x and row y, the corresponding fractional grid column and row are (x + 0.5) / 4 and (y + 0.5) / 4. The exported grid samples the fitted surface every four voxels. Interpolation of that coarser grid is approximate.

| File | Meaning |
|---|---|
| `ink.tif` | Float32 two-direction ink scores on the central view, from 0 to 1 |
| `ink.png` | Rounded 8-bit scores, white is high, no contrast adjustment |
| `stack.tif` | 18 float32 CT planes on the same pixel centers, from +8.5 to −8.5 voxels along the selected normal |
| `view128.npy` | 128² score view for the [point test](sign-846b.md) |
| `patch.tifxyz` | Editable native-coordinate grid with volume ID, pitch four |
| `loupe.json` or `focus.json` | Source, orientation, blocks used, grid diagnostics and timing |

The score map stays tied to the original fit. Manually editing TIFXYZ does not update the scores. Keep generated views private and follow the [data licenses](../../DATA_SOURCES.md). Credit Angelotti et al., the Vesuvius Challenge and PHerc. 211 tracers, the Villa team, Domenico Russo and ruiconte. [Code](ink_loupe.py) · [Test](test_loupe.py)
