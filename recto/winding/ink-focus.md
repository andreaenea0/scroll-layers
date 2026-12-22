# Open the CT around a VC3D Focus

Choose a location in the public Vesuvius catalog. Copy the scan URL and the Focus coordinates. With just those two strings you can look for ink, trace a face through the point, or open a separate project for editing. All files and edits use the **original L0 coordinates**. No full scroll download, conversion to a local frame or C++ build is needed.

[Browser tool for a marked face](point-web.md#trace-from-a-vc3d-focus) · [CPU runner](ink_focus.py) · [VC3D importer](ink_focus_view.py) · [Offline tests](test_focus.py) · [CT and weights](../../DATA_SOURCES.md)

**To see an ink map around a point on one face**, use [Ink Loupe](ink-loupe.md). It fits a curved view, returns an 18-plane CT stack and opens a 3D grid using this same importer.

## Try PHerc. 841

Use a fresh Python 3.12 environment at the repository root. For all modes including the ink search use the [CPU installation](hunt-demo.md#install). Install OpenCV too for the single-mark mode or the offline tests. If you only want to fit a marked sheet you can skip Torch and use the smaller environment below.

```sh
python3 -m pip install numpy scipy tifffile zarr numcodecs opencv-python-headless
python3 -m recto.winding.test_focus
url='https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0841/volumes/20250821151531-9.366um-1.2m-113keV-masked.zarr'
```

**When you know a point on the desired face**, use an integer XYZ mark at least 72 voxels inside every edge. The fit uses a 145³ window and returns a 33 × 33 grid. It needs no model weights.

```sh
python3 -m recto.winding.ink_focus "$url" marked --cache cache --fetch \
    --xyz '3599, 4159, 14285' --on-sheet
```

**When you only know the region**, leave out `--on-sheet`. This needs Torch and the other [CPU dependencies](hunt-demo.md#install). The Focus selects a 256³ crop. The search has no seed constraint. The first call below reads the scan metadata and reports the missing CT blocks, without fetching them or loading the model.

```sh
python3 -m recto.winding.ink_focus "$url" search --cache cache --fetch \
    --xyz '3584, 4160, 14336' --plan
python3 -m recto.winding.ink_focus "$url" search --cache cache --fetch \
    --xyz '3584, 4160, 14336' --max-mib 24
```

This returns a 3D score overlay, review points and up to three [Ink Hunt](ink-hunt.md) proposals. It downloads 38 pinned Villa files and about 273 MB of Argus v3 weights once if missing. Use `--fp32` on older CPUs. Check the [reader and model terms](../../DATA_SOURCES.md#ink-from-raw-ct-crops) first.

**Try a different reader or choose the reading direction.** In the search command, `--reader-v3` selects Domenico Russo’s [pinned Reader V3](ink-depth-v3.md) checkpoint (about 138 MB). `--face` applies the [per-sheet direction rule](ink-face.md) with either checkpoint. The output folder records the detector and direction. The default stays Argus v3 with equal weights. Use a new folder for each run.

```sh
python3 -m recto.winding.ink_focus "$url" search-v3 --cache cache --fetch \
    --xyz '3584, 4160, 14336' --reader-v3 --face --threads 1 --max-mib 24
```

With a warm cache this took **179.5 s** on one CPU reader thread. It made 156 reader calls, selected 12 review points, and exported three proposals with 20,847, 19,896 and 15,252 vertices in rank order. The Linux VC3D build below imported and re-exported all **55,995** positions unchanged. On reopening, the largest Focus coordinate difference was 0.00049 voxel. The same 841 crop SHA-256 starts with `7616da5964dd`. This was a file and coordinate test. The [three-panel test](ink-face-panels.md) measures ink scores separately. No proposal is guaranteed to follow the intended face across a contact. Inspect its XY intersections first.

**When two traces diverge**, [ask for a second inspection point](ink-steer-results.md#try-it-in-vc3d). VC3D opens at the suggested location. If you can follow the same face, supply one confirmed point to correct the grid without running the reader again.

**When you have several marks on one face**, export one VC3D point collection. The code keeps subvoxel positions, checks the declared scan and scale, and fits a single [guided sheet](ink-tie.md). The optional [slope correction](ink-slope-results.md) can move the grid substantially between marks. Inspect it there. Use `--plan` first as distant marks can require many tiles.

```sh
python3 -m recto.winding.ink_focus "$url" guided --cache cache --fetch \
    --collection one-face.json --slope --plan
python3 -m recto.winding.ink_focus "$url" guided --cache cache --fetch \
    --collection one-face.json --slope --max-mib 64
```

## Edit in VC3D

You can import the resulting TIFXYZ into a full L0 scan yourself or have a fresh Linux VC3D process create a separate review project. The latter uses VC3D's built-in object importer. We tested the x86-64 [adbc99a build](https://github.com/ScrollPrize/villa/releases/download/latest/VC3D-adbc99a-2026-12-21-linux-x86_64.AppImage) of 21 December 2026. The rolling release changes. Confirm this exact file before using these instructions.

```sh
image=VC3D-adbc99a-2026-12-21-linux-x86_64.AppImage
echo '0affee8fad38c43909d4415d52b3604808146f175cfec3778576767935af27ae  '"$image" | sha256sum -c -
```

After a successful check, in a folder with no existing `squashfs-root`, extract the image and set `app` to the absolute path of its AppRun. Run the Python commands at the repository root.

```sh
chmod +x "$image"
"./$image" --appimage-extract
app="$PWD/squashfs-root/AppRun"
python3 -m recto.winding.ink_focus_view search review --appimage "$app"
```

Replace `search` by `marked` or `guided` for the other modes. Give each a **new** project folder. Use `--offscreen` to import, re-export, compare all positions and holes, then close. After the first session closes, reopen the same project with its original source folder. The following command restores Focus, the first available proposal by rank, intersections and the overlay, without reimporting surfaces or replacing your edits. Keep the two folders in place.

```sh
python3 -m recto.winding.ink_focus_view search review --appimage "$app" --reopen
```

Opening the project directly in VC3D can leave the Focus in an unfetched part of the scan. Pan alone does not set the slice depth. In a separate process started with a temporary configuration, the launcher uses [Ctrl-click navigation](https://github.com/ScrollPrize/villa/blob/adbc99aab32a9b3c960b4da54c25d2ccc8247433/volume-cartographer/apps/VC3D/ViewerManager.cpp#L537-L576) in XY and XZ. It verifies all three Focus coordinates to 0.1 voxel. Only use the launcher with a review you created and closed. It does not connect to your current VC3D session.

**Look at the underlying CT.** Toggle the magenta scores and scroll several slices in each direction across close approaches. The first proposal is a candidate for inspection. A smooth line can jump layers in a contact. If the surface leaves the intended sheet, mark a point on either side of the ambiguity and fit again.

## Other regions and levels

On the public CT in VC3D use [Copy URL](https://github.com/ScrollPrize/villa/blob/adbc99aab32a9b3c960b4da54c25d2ccc8247433/volume-cartographer/apps/VC3D/ProjectWorkspace.cpp#L894-L904) and [Copy coordinates](https://github.com/ScrollPrize/villa/blob/adbc99aab32a9b3c960b4da54c25d2ccc8247433/volume-cartographer/apps/VC3D/CWindow.cpp#L5305-L5313). Work at L0 if possible. With `--xyz`, specify `--level L` for a coarser [working level](https://github.com/ScrollPrize/villa/blob/adbc99aab32a9b3c960b4da54c25d2ccc8247433/volume-cartographer/docs/open_data_catalog_import.md#L23-L32). The script uses the URL's `#vc-base-scale=L` if present or assumes zero. It multiplies the coordinates by 2 raised to L. For collections use the file's scale or `--point-scale` in stored units per native voxel. Without either, the points are assumed native. Level and acquisition ID are different things.

The [1447 Focus](https://github.com/ScrollPrize/villa/pull/2997) uses the [public VC3D example](https://github.com/ScrollPrize/villa/pull/2561#issuecomment-7254954596). Here `--aligned` snaps the start to a block boundary, reducing 27 blocks to eight. This changes the input crop and can change the proposals. Only the search supports this option.

```sh
url1447='https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc1447/volumes/20250521151220-8.640um-1.2m-116keV-masked.zarr'
python3 -m recto.winding.ink_focus "$url1447" other --cache cache --fetch \
    --xyz '4171, 4171, 12148' --aligned --max-mib 16
```

Only native public Vesuvius S3 Zarr v2 CT scans matching [these checks](../../scroll_layers/scan.py) are supported. A request exposes the block keys to the data host. The CT cache and output require separate space. `--max-mib` caps the size of **new decoded CT blocks** at 2 MiB each. This excludes the model, metadata, output and any transfers after a retry. Drop `--fetch` to use only an existing cache.

## Files and test results

- `focus.json` identifies the region, source, acquisition, voxel pitch and SHA-256 values for the decoded blocks. The score window can be smaller than the block coverage.
- `ct.zarr` has the native shape but contains **only the requested blocks**. Missing blocks display as zero. Never interpret a black region outside the download as damage or evidence of blank papyrus.
- In search mode, `ink.zarr` stores zero for unmeasured voxels and 1–255 for the score range. Check `surfaces/rank-*.tifxyz` and the optional `review.json`. In marked mode use `patch.tifxyz`. In collection mode use `guided/sheet.tifxyz`.
- VC3D stores its own editable copies in the project. The first import writes `import.json`. When finished, export from the project to keep edited surfaces in the native frame.

On the Linux build above we imported and re-exported the following grids offscreen. Each had exactly the original valid coordinates and missing positions. The first grid was activated with intersections in all three views. We toggled editing and ran a separate reopening test. The largest measured Focus error was below 0.001 voxel.

| PHerc. | Input | Decoded CT | Vertices verified in VC3D |
|---|---|---:|---:|
| 841 | Search at 3584, 4160, 14336 | 24 MiB | 20,272 + 20,848 + 15,067 |
| 1447 | Aligned search at 4171, 4171, 12148 | 16 MiB | 19,244 + 18,819 + 18,090 |
| 841 | Single mark at 3599, 4159, 14285 | 24 MiB | 1,089 |
| 841 | Three simulated marks from a [browser patch](point-web.md), stored at half scale | 54 MiB | 14,686 |

Each search attached 12 review points and one volume of ink scores. With cached inputs the reader took 156 calls for 841 and 180 for 1447. The 256³ uint8 crops have these SHA-256 digests in ZYX order.

```text
841   7616da5964dddff2b255e97e269e3062c253f58dbbd8bd5fd421525d90b00845
1447  52ac36271453d564fdf6501c183bbbcfaeff5a6ec4c43bfb30a79393787f6839
```

The three-mark run used vertices (16,16), (7,8), (23,7) in the initial browser export on 841, indexed from zero. The largest constraint error was 0.00038 voxel. These checks cover computation, coordinate handling and file compatibility. They do not measure tracing accuracy, time saved by a human, or improvement over GrowPatch.

Research use of the public CT and its derivatives is subject to [CC BY-NC 4.0](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/LICENSE.txt). Credit the Vesuvius Challenge, Angelotti et al., Villa contributors and the Argus team as detailed in [Data sources](../../DATA_SOURCES.md).
