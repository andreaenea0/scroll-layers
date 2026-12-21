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

The new project includes `ink-cube.vcproj`, `surfaces.vcobj`, `ct.zarr`, `ink.zarr` and `coordinates.json`. Keep these files together. The original grids remain unchanged. The new surfaces belong to the **local 256³ crop**. Add the XYZ offset in `coordinates.json` before using any edited coordinates on the original scan. On reopening, select the overlay or intersections again if needed.

Inspect the path in XY and on nearby slices before enabling editing. The magenta score can persist on another surface. Check all ranks in a crowded stack. The first suggestion is not always the closest to the labelled sheet.

## Integration check

We ran the official viewer with `--offscreen` through the same [project launcher](ink_view.py) on the public PHerc. 841 crop. The peak command opened one bound grid in 7.04 seconds. The three-proposal command opened three. Including prediction on one CPU reader thread, writing the dense review and first viewer launch took 200.29 seconds on a shared machine. In each project the first grid became active and its intersections were enabled in all three plane views. After closing the viewer we reopened each saved project in a new process. Both volumes were present. Every grid could be activated, switched into editing mode and returned to view mode. The check did not edit any vertices, assess sheet identity or measure human review time.
