# Check a PHerc. 211 surface

**[Download the review ZIP](https://raw.githubusercontent.com/andreaenea0/scroll-layers/main/examples/PHerc0211.zip)** · 1,317,859 bytes  
SHA-256 `43927cf0777858e400c5157561e8a93054ef6f76f282c4a4c0052e2f3936c842`

## Compare two paths offline

1. Extract the ZIP and open **review.html** in a recent browser. No installation or scan download is required.
2. Start with **CT only**. Step through the five native XY sections at offsets −6, −2, 0, +2 and +6 from the nearest slice. Follow the same face of the papyrus through the stack.
3. Toggle A and B separately. Select either detail to see it in the wider surface. Hatching indicates missing geometry. Look for an intersection crossing a gap, jumping to the next winding or losing the sheet under a fold.
4. Choose A, B, Both, Neither or Unclear. You may skip any site. Method order changes by site. Leave the published trace and method names hidden until you have made your choices if you want to compare the paths without these cues.
5. **Save review JSON** keeps a local record with site coordinates, method order and your choices. The viewer sends nothing. Closing or reloading the page loses unsaved choices. The saved JSON is separate from the VC3D points.

Each site is a high-priority location in a different fifth of the fitted grid, selected before consulting the reference for overlays. The ordering is deterministic. This small, deliberately difficult sample cannot estimate whole-surface accuracy. An existing public trace can also contain errors.

## Inspect in VC3D

The extracted TIFXYZ is a surface. It requires a separate VC3D review project and matching CT for live inspection.

- For this ZIP, activate **PHerc0211, acquisition 20250821151803, native level 0, 9.362 µm**. The [exact source](../DATA_SOURCES.md#guided-continuation) and full URL in `README.txt` distinguish it from other scans. For a different output, use its own acquisition.
- Select or attach a writable surface store in that project. In builds with the Stores menu use **File → Stores → Import from Folder → tifxyz surfaces**. Import the whole `PHerc0211-Scroll-Layers.tifxyz` folder, including its mask and metadata. Menu names can vary by build.
- The coordinates are absolute native XYZ. Bind to the active volume at **Scale 1** only after checking that it is that exact level-zero scan in the same frame. The grid pitch of 20 voxels and the TIFXYZ `scale` of 0.05 describe sampling within the surface. They do not rescale XYZ.
- Load `inspect.json` as a point collection in a separate review workspace. Check the first position near XYZ (3916.91, 3702.50, 8067.55) against the viewer at Z = 8068 before interpreting any overlay. Stop if the frame, orientation or landmarks disagree. Inspect adjacent planes and the full 3D neighborhood before accepting a patch. Never load a reviewer's saved choices as a point collection.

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

[Scan credits and data license](../DATA_SOURCES.md#guided-continuation) · [Site selection and packaging](../bench/review_pack.py) · [Viewer source](../bench/review_page.py)
