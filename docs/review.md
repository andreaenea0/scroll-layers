# Check a PHerc. 211 surface

**[Download the review ZIP](https://raw.githubusercontent.com/andreaenea0/scroll-layers/main/examples/PHerc0211.zip)** · 1,319,492 bytes  
SHA-256 `a5ea97a5e345da75bac9cbfce6bda3ddf0de47b43e9fd7a59326db95373f8809`

## Compare two paths offline

1. Extract the ZIP and open **review.html** in a recent browser. No installation or scan download is required.
2. Each location opens on **CT only**. Step through the five native XY sections at offsets −6, −2, 0, +2 and +6 from the rounded midpoint of the two proposed positions. Follow the same face of the papyrus through the stack.
3. Toggle A and B separately. Select either detail to see it in the wider surface. Hatching indicates missing geometry. Look for an intersection crossing a gap, jumping to the next winding or losing the sheet under a fold.
4. Choose A, B, Both, Neither or Unclear. You may skip any site. The viewer shuffles method order on opening, with two or three sites per side. Leave the published trace and method names hidden until you have made your choices if you want to compare the paths without these cues.
5. **Save review JSON** keeps a local record with site coordinates, method order, your choices, optional notes and whether names or the reference were displayed at that site before the recorded vote. The viewer sends nothing. Closing or reloading the page loses unsaved choices. The saved JSON is separate from the VC3D points.

Each site is a high-priority location in a different fifth of the fitted grid, selected before consulting the reference for overlays. The common section center gives both paths the same treatment. Selection still depends on one proposal and visual cues may identify a method. This small, deliberately difficult sample cannot estimate whole-surface accuracy. An existing public trace can also contain errors.

## Inspect in VC3D

The extracted TIFXYZ is a surface. It requires a separate VC3D review project and matching CT for live inspection.

- For this ZIP, activate **PHerc0211, acquisition 20250821151803, native level 0, 9.362 µm**. The [exact source](../DATA_SOURCES.md#guided-continuation) and full URL in `README.txt` distinguish it from other scans. For a different output, use its own acquisition.
- Select or attach a writable surface store in that project. In builds with the Stores menu use **File → Stores → Import from Folder → tifxyz surfaces**. Import the whole `PHerc0211-Scroll-Layers.tifxyz` folder, including its mask and metadata. Menu names can vary by build.
- The coordinates are absolute native XYZ. Bind to the active volume at **Scale 1** only after checking that it is that exact level-zero scan in the same frame. The grid pitch of 20 voxels and the TIFXYZ `scale` of 0.05 describe sampling within the surface. They do not rescale XYZ.
- **Without importing points**, click the integer **VC3D Focus** field in the viewer, copy the selected text and paste it into [Focus in VC3D](https://github.com/ScrollPrize/villa/blob/728f25b/volume-cartographer/apps/VC3D/CWindow.cpp#L3792-L3800). Press Enter. Keep **Use axis-aligned slice planes** enabled. Focus updates on every plane. The first central section is at `3910, 3706, 8067`. Its center can differ from the actual mesh vertex, which is shown separately.
- Stop if the frame, orientation or landmarks disagree. Inspect adjacent planes and the full 3D neighborhood before accepting a patch. The ZIP also includes `inspect.json` for the native point collection adapter. Import from Folder accepts surfaces and fibers. Use the store below for points in the GUI.

### Open both objects from one file

**[Download the VC3D store](https://raw.githubusercontent.com/andreaenea0/scroll-layers/main/examples/PHerc0211.vcobj)** · 712,704 bytes  
SHA-256 `2a211bdab2a4cf1119c354da78a0188d016b2bcccd316284fe52d48dda871fff`

Use this route as an alternative to folder import. The store contains both the surface and its five markers. It requires the same PHerc0211 volume with catalog ID `20250821151803` and coordinate scale 1. The CT remains in your own project.

1. In a separate review project use **File → Stores → Attach Read-only Store**. Select `PHerc0211.vcobj`. In [Show Surfaces From and Show Point Collections From](https://github.com/ScrollPrize/villa/blob/728f25b/volume-cartographer/apps/VC3D/MenuActionController.cpp#L2266-L2289), include the attached store.
2. Open **PHerc0211 checks 1 to 5**. [Double-click a point](https://github.com/ScrollPrize/villa/blob/728f25b/volume-cartographer/apps/VC3D/CWindow.cpp#L5321-L5327) to center the scan on its mesh vertex. Use the integer focus above to match the browser's exact comparison plane.
3. The surface UUID is `8e6530d7-9497-5adf-8640-64528dbfe0cd` and the collection UUID is `2150e399-ce1a-58d5-b168-ec3cb8703e15`. They match the files in the ZIP. Keep the two import routes in separate projects to avoid duplicate identifiers. Never use a saved reviewer response as a point collection.

We checked the file as a standalone SQLite store, copied it to an empty directory and used the [native object exporter](vc3d.md) to retrieve each object. Both coordinates and IDs matched. These GUI navigation instructions follow the upstream source. The verification used command-line tools.

## What was measured

The fit starts at 490 positions sampled from five published rows. It recovers 14,166 of 15,714 reference cells in the 5.52 cm² region. Cubic interpolation recovers 8,236. Of the 15,339 proposed cells, 327 are at least eight voxels away in the reverse check. This is a [development example](spans.md), with an existing mesh for comparison. No reading of text or independent human assessment is claimed.

The December 18 VC3D Linux tools read the packaged surface directly. `vc_tifxyz2obj --no-inpaint` used 15,883 vertices and produced 30,678 triangles. Each vertex matched a distinct exported vertex within 0.000001 voxel. All five review markers are on exported vertices.

`vc_render_tifxyz` rendered one 5,840 × 1,100 plane using 469 native chunks in the original coordinate frame. We drew 10,000 distinct complete cells with a fixed seed and compared one interior pixel center per cell to our bilinear surface and trilinear CT sampler. The mean absolute difference was 0.248 intensity units out of 255, the maximum was 0.527 or less and 9,963 rounded samples matched exactly. These checks cover import by the two command-line tools and agreement of renderers. They do not establish winding identity or test the graphical interface.

## Reproduce

From the [installed checkout](../README.md#try-it-on-real-ct), in a fresh output directory, run the following. The first two commands after installation rebuild the surface, then construct the archive. They verify the input, CT window and result digests against the [registered example](../evidence/revised/registered-0211.json). The archived bytes can depend on the TIFF, PNG and compression libraries.

```bash
python -m pip install -e '.[review]'
python -m bench.wide_example --case 211-5s --fetch --cache cache --out output/large
python -m bench.review_pack --run output/large --fetch --cache cache --out output/PHerc0211.zip
```

To check the repository ZIP with the pinned VC3D build, follow the [AppImage verification instructions](paired.md) and pass its extracted launcher. The [native check](../bench/review_native.py) verifies the packet, launcher and two executables. It uses temporary local symlinks to the CT cache and needs about 938 MiB of cached raw CT. Omit `--fetch` with a populated cache.

```bash
python -m bench.review_native --apprun /path/to/squashfs-root/AppRun --cache cache --fetch
```

With the [object-store tools](vc3d.md#try-a-complete-interchange-on-pherc0800) installed, check the separate store against the ZIP. This uses a temporary copy. It opens no live project.

```bash
python -m pip install -e '.[review,vc3d]'
python -m bench.review_store --bin "$VC_OBJECT_BIN"
```

[Scan credits and data license](../DATA_SOURCES.md#guided-continuation) · [Site selection and packaging](../bench/review_pack.py) · [Viewer source](../bench/review_page.py)
