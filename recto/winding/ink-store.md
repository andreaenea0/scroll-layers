# Open CT, ink and editable surfaces in VC3D

This optional Linux workflow creates a **new local project** with the CT, the score volume and editable candidate surfaces together. It selects the first surface and displays its intersections on the three plane views. Scroll Layers never needs to connect to another VC3D session.

For a quick test start with [the PHerc. 841 review](ink-cube.md#inspect-an-ome-zarr-volume-and-mark-locations-in-vc3d). Or use the [three-proposal run](ink-hunt.md#local-use) on a local Zarr scan. Keep the same Python environment.

## Build once

This integration uses the published [Villa object store API](https://github.com/ScrollPrize/villa/blob/f7756c758c450880389ca0e48acc0d3a95b43099/vc_object_store/include/vc_object_store/objects/SurfaceCreate.hpp) and the [VC3D Agent Bridge](https://github.com/ScrollPrize/villa/blob/f7756c758c450880389ca0e48acc0d3a95b43099/volume-cartographer/apps/VC3D/agent_bridge/SPEC.md). It needs a C++20 compiler and one specific [official Linux x86-64 build](https://github.com/ScrollPrize/villa/releases/tag/stable). The release tag may move. Check the filename and digest before running.

```sh
image=VC3D-f7756c7-2026-11-03-linux-x86_64.AppImage
echo "17d9f2649c5f42b76c39e4e09ec87412002f505577e48400693c477b581e9c05  $image" | sha256sum -c -
```

With a matching executable in a folder without an existing `squashfs-root`, extract it once. Run the Python commands from the Scroll Layers checkout, setting `app` to the extracted AppRun. If VC3D is already extracted, skip the first command.

```sh
"./$image" --appimage-extract
app="$PWD/squashfs-root/AppRun"
python3 -m recto.winding.ink_store cache/store --appimage "$app" --fetch
```

The [builder](ink_store.py) checks the core library and bundled loader, downloads eight matching [Villa](https://github.com/ScrollPrize/villa/tree/f7756c758c450880389ca0e48acc0d3a95b43099) headers and the [nlohmann/json 3.11.3](https://github.com/nlohmann/json/tree/v3.11.3) single header, verifies their SHA-256 digests and compiles the [writer](ink_store.cpp) with g++. We used g++ 14. The writer uses the runtime from that AppImage. No system libraries are installed. For other builds use the [TIFXYZ output](ink-hunt.md) and VC3D's **File → Object Store → Import from Folder** with the corresponding native volume.

## Choose a starting point

From an Ink Cube review, take peak 1 and trace the connected surface around it. Use a fresh project directory.

```sh
python3 -m recto.winding.ink_view review click-project \
    --appimage "$app" --writer cache/store/ink-store --peak 1
```

To inspect three ranked proposals, use a folder produced by `ink_hunt` with `--review`. The current exporter puts a CT digest in `candidates.json`. The viewer checks it and the origin to avoid loading a grid onto the wrong crop.

```sh
python3 -m recto.winding.ink_view candidates/review hunt-project \
    --appimage "$app" --writer cache/store/ink-store --hunt candidates
```

The new project includes `ink-cube.vcproj`, `surfaces.vcobj`, `ct.zarr`, `ink.zarr` and `coordinates.json`. Keep these files together. The original grids remain unchanged. The new surfaces belong to the **local 256³ crop**. Use [the return command below](#return-a-saved-edit-to-the-original-scan) after editing. On reopening, select the overlay or intersections again if needed.

Inspect the path in XY and on nearby slices before enabling editing. The magenta score can persist on another surface. Check all ranks in a crowded stack. The first suggestion is not always the closest to the labelled sheet.

## Integration check

We ran the official viewer with `--offscreen` through the same [project launcher](ink_view.py) on the public PHerc. 841 crop. The peak command opened one bound grid in 7.04 seconds. The three-proposal command opened three. Including prediction on one CPU reader thread, writing the dense review and first viewer launch took 200.29 seconds on a shared machine. In each project the first grid became active and its intersections were enabled in all three plane views. After closing the viewer we reopened each saved project in a new process. Both volumes were present. Every grid could be activated, switched into editing mode and returned to view mode. The check did not edit any vertices, assess sheet identity or measure human review time.

## Return a saved edit to the original scan

After inspecting the candidates, save the surface edits in VC3D and close the local project. For example, to keep **the second proposal** from the three-grid run on PHerc. 841, point [ink_return](ink_return.py) at the project folder and the original **native level-zero scan**. Use reader **protocol 2** for this return. The earlier helper did not recognize the canonical `valid` array or `growth_exclusions`. If you built it before this update, [build again](#build-once) in a new directory such as `cache/store2` and use that writer below. Re-export previously edited masks from the original saved review.

```sh
python3 -m recto.winding.ink_return hunt-project scan.zarr corrected \
    --rank 2 --volume-id 20250821151531 \
    --appimage "$app" --writer cache/store/ink-store
```

Omit `--rank` for a single grid. Use `--surface UUID` for a renamed surface. The command lists the matching IDs if the choice is ambiguous. Use the actual target volume ID. When `scan.zarr/meta.json` declares a UUID, you may omit `--volume-id`.

1. The command checks all 16,777,216 CT values against the original scan at the recorded origin. It checks the local grid's volume binding and reads its **current saved geometry** via the [read-only object store](https://github.com/ScrollPrize/villa/blob/f7756c758c450880389ca0e48acc0d3a95b43099/vc_object_store/include/vc_object_store/objects/ObjectStore.hpp).
2. The output is a **new folder** with one native `surfaces.vcobj` for a fresh VC3D project and one equivalent `surface.tifxyz` for import into a project on the original scan. Use one of the two. The local project and any existing full-scan project remain unchanged.
3. The tool translates stored XYZ, retains the grid scale and keeps the visible geometry separate from hidden edits. It reopens the new store to check the binding, mask, scale and every coordinate. `return.json` records the source revision, CT digest, crop offset, new ID, valid vertex count and maximum float32 rounding error.

This exports one geometry snapshot with validity and growth exclusions. Unrelated channels, relationships, review decisions and history stay in the local project. It assumes a translation from a 256³ crop and rejects out-of-crop vertices. There is no registration, rotation, scaling or merging with a pre-existing segment.

### Preserve intentional holes

VC3D can retain a masked vertex's coordinates, or erase the XYZ and leave an exclusion. The [store's validity array](https://github.com/ScrollPrize/villa/blob/f7756c758c450880389ca0e48acc0d3a95b43099/vc_object_store/src/geometry/ArrayLayout.hpp#L52-L60) is named `valid`. The [edit code](https://github.com/ScrollPrize/villa/blob/adbc99aab32a9b3c960b4da54c25d2ccc8247433/volume-cartographer/apps/VC3D/segmentation/SurfaceGridEdit.cpp#L156-L186) can also set `growth_exclusions` independently of XYZ.

- The new store keeps hidden coordinates behind validity, translated by the same origin. Masked stored vertices also receive an exclusion marker if one is missing. In the TIFXYZ, their XYZ is −1 to keep them invisible to simple XYZ readers. The new store is the copy to use if the hidden coordinates are needed. The TIFF copy writes validity as `mask.tif` and exclusion markers as `growth_exclusions.tif` when present.
- Ordinary padding with absent XYZ gets no exclusion. A conflict between an explicitly visible point and an exclusion stops the return. The helper accepts grid-sized single-byte validity and growth markers. It checks visibility, stored geometry and the exclusion plane after reopening the new object store.
- In a second controlled test on the same PHerc. 841 proposal, we put three 3 × 5 holes in the grid. One had hidden coordinates, one was erased with markers, one was ordinary missing material. Of 20,848 originally visible vertices, 20,803 remained visible. **All 30 exclusions survived and the other 15 holes remained unmarked** in both formats. The VC3D store retained all 15 hidden locations. The source digest stayed unchanged, the largest translation discrepancy was zero and the official Linux viewer activated the returned surface for editing. This was a constructed test using an actual CT proposal and the object-store API.

[The pitch-20 repair tool](../../docs/mend.md) now checks the same exclusion marker, including cells with no XYZ. Its input pitch differs from these fine review grids.

### Saved-edit test on PHerc. 841

On the same [PHerc. 841 crop](ink-hunt.md#local-use) we opened a newly created temporary object store through the official library, displaced a 9 × 9 block of the second surface by 0.6875 voxel in X and removed a separate 3 × 5 block. We committed a new geometry revision, closed the store, and chose rank two from the three proposals. This was a controlled software edit to test persistence and coordinate handling.

- **20,833 of 20,848** originally valid vertices remained. Every coordinate of every retained vertex was exactly the edited value plus the XYZ origin (3456, 4032, 14208). All 9,887 missing positions were preserved in both formats. The source store's file digest was unchanged by export.
- A one-byte change in a test copy of the original scan stopped the export before any output was created.
- We opened a fresh project using the new store and the original native coordinate frame (a local Zarr with the tested raw region populated). The official viewer listed exactly one surface bound to volume `20250821151531`. It activated that UUID and enabled editing.

[Reader and writer source](ink_store.cpp) · [Data credits and terms](../../DATA_SOURCES.md)
