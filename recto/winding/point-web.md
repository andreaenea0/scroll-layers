# Follow a layer in a local browser

**[Download Point Patch](https://github.com/andreaenea0/scroll-layers/raw/refs/heads/main/recto/winding/point-patch.html)** · [Source](point-patch.html) · [One-point results](point-128-results.md) · [Additional marks](point-marks-results.md)

Save the single HTML file and open it locally in a current desktop browser. If GitHub shows the code, use **Download raw file**. There is no server, installation, model or account. Computation runs on your CPU. Network use starts when you request public data.

## Trace from a VC3D Focus

1. Save **[the HTML tool](https://github.com/andreaenea0/scroll-layers/raw/refs/heads/main/recto/winding/point-patch.html)** and open it. In **Trace from VC3D Focus**, choose **PHerc. 841** or **PHerc. 1447** to fill the fields. Check the planned block count. Only **Download & trace** starts the CT request.
2. To use your own location, select L0 in VC3D, use [Copy URL](https://github.com/ScrollPrize/villa/blob/adbc99aab32a9b3c960b4da54c25d2ccc8247433/volume-cartographer/apps/VC3D/ProjectWorkspace.cpp#L894-L904) on the public CT, then [copy the Focus XYZ](https://github.com/ScrollPrize/villa/blob/adbc99aab32a9b3c960b4da54c25d2ccc8247433/volume-cartographer/apps/VC3D/CWindow.cpp#L5305-L5313) on the sheet you want. Paste both strings. An example is `3599, 4159, 14285` on 841. If you copied coordinates at [a coarser working level](https://github.com/ScrollPrize/villa/blob/adbc99aab32a9b3c960b4da54c25d2ccc8247433/volume-cartographer/docs/open_data_catalog_import.md#L23-L32), set **VC3D level** to match. Auto uses the level in the URL or L0. The viewer multiplies by 2 raised to that level before cropping. Use a Focus that yields integer native coordinates.
3. **Download & trace** reads the header and 1 to 8 native blocks, 2 to 16 MiB uncompressed. The viewer puts the selected voxel at (64, 64, 64) of the cube. It locks the origin and scan ID for export. The first square is a hypothesis. Use **Find disagreement** and inspect the CT before adding a mark. Always check the layer in nearby slices. Choose **Download current fit** to save an editable 32 × 32 TIFXYZ. Open it against L0 of the same acquisition. Export your work before starting another cube.

A verified missing block has the Zarr fill value zero. At an edge between that fill and observed CT, a tracer can mistake the seam for a physical sheet. The viewer now stops before tracing when **any requested block is absent**, reports the missing Z/Y/X keys and leaves the previous view intact. It also stops if all requested blocks are individually constant. A block received with zeros remains a present block. Present chunks can still contain masked regions. The exported `trace.json` records the ordered keys, availability and whether each block was constant. A local cube or a packaged sample has unknown original block coverage.

This mode reads public Vesuvius S3 Zarr v2 scans with uncompressed C-order uint8 data, slash-separated 128³ blocks and zero fill. Use a native point at least 64 voxels inside every edge. For compressed scans or a private source, open a local cube. Requests go to the public S3 bucket. The service sees your IP address and block keys, which identify the vicinity. Exact marks and edits stay local. The **9B** example and sample selector use the pinned public GitHub repository. You can also disconnect and open your own file.

| Preset | XYZ in original scan | Blocks | First suggested disagreement |
|---|---|---:|---:|
| [841](hunt-demo.md) | 3599, 4159, 14285 | 8 | 12.8 voxels |
| [1447](https://github.com/ScrollPrize/villa/pull/2997) | 4171, 4171, 12148 | 8 | 10.8 voxels |

These are differences between algorithms at the first suggested inspection site. Neither measures distance to a correct surface. The 841 point is the rounded position of the top [Ink Hunt](ink-hunt.md) proposal. The 1447 coordinates come from a public VC3D test. We did not compare accuracy to GrowPatch at that point.

## First trace

1. Choose **Try PHerc. 9B**. This fetches sample A and starts at a labeled blank point. The first patch appears before the independent joint path finishes.
2. Follow the orange line through successive XY, XZ and YZ sections with the wheel or sliders. Turn off Surface to check the CT alone. Click in two sections to position the crosshair in all three dimensions.
3. Switch between the patch, joint path and plane. **Find disagreement** visits a location where the patch and joint path disagree. Follow the same face from an earlier separated slice. Click the intended surface and use **Add mark**, or skip the location. A suggested position is a request for inspection. Its depth may be wrong.
4. Inspect the refitted surface and CT at several offsets. The lower right view samples the proposed sheet on its projected grid. It shows raw CT with a contrast adjustment. It does not show predicted ink. The optional label points are existing annotations.
5. Under Export, choose a fixed base if you prefer one path to the reweighted fit. Extra marks move that base through all the constraints. Only **Current fit** is saved. Check its long-edge warning and the original volume ID before downloading.

One useful failure case is **814 A**. Select the sample, load it and trace from the initial crosshair. Compare the original patch with the joint path, especially near small Z in XZ sections at Y = 64 through 96. The two paths start near the same point and then diverge. On this crop the joint estimate places 130 of 174 marked ink positions within two voxels, against 16 for the patch. Even the better score cannot establish the same sheet at an unlabeled crossing. Avoid extending the trace through a split you cannot resolve.

## Local input and VC3D output

Supply a 128 × 128 × 128 uint8 CT block in ZYX order. For an existing C-order volume `ct` at native resolution, use NumPy to save a block from its lower corner.

```python
import numpy as np

def save_cube(ct, x, y, z):
    block = np.asarray(ct[z:z+128, y:y+128, x:x+128])
    assert block.shape == (128, 128, 128) and block.dtype == np.uint8
    np.savez_compressed("cube.npz", ct=np.ascontiguousarray(block),
                        origin_zyx=np.array([z, y, x], dtype="<i8"))
```

Open an NPZ with `ct`, an unsigned byte NPY, or exactly 2,097,152 raw bytes in C order. Compressed NPZ requires browser support for raw deflate. Optional `sup` and `ink` arrays are nested binary byte masks. The selected initial point for an annotated example is the supported non-ink voxel closest to the middle. Tracing itself uses only the CT and first point. With a local file, place the first mark seven or more voxels from every cube face. The score table uses the masks for comparison and excludes points close to any confirmed mark. Only the Current fit row uses the extra marks.

The ZIP contains a new TIFXYZ folder with three 32 × 32 float32 TIFFs, `meta.json` and a trace record. Extract the folder before opening it. Set the cube origin in XYZ and supply the ID of the matching full-resolution volume. The surface is shifted to native coordinates and records `coordinates.volume_uuid` and `coordinates.scale_factor = 1` when an ID is supplied. The separate `scale` is [0.25, 0.25] because one grid step spans four voxels. Raw inputs start at local origin zero with no volume binding. Saving the sample does not include any CT data. Check your rights to share derived surfaces.

**Limits.** One height per projected position cannot turn back on itself. The square can extend into holes, voids or a neighboring turn. Point Patch bounds the original row and column edges. Extra marks or a different base can remove that guarantee. The joint estimate alone can miss the first point. Review every proposed surface in the scan. Use a new cube and first mark after a major change in orientation.

## Ask a reviewer about one disputed route

Trace the cube and move the crosshair to a disputed location at least 14 projected voxels from the seed. Expand **Prepare an independent check**. Download the ZIP, extract it, and keep the JSON key separate. Compare the PDF to the original scan before using it. It contains actual CT pixels. Confirm the scan's license and any confidentiality restrictions before sharing anything.

The PDF hides the method names. It randomly assigns A and B to the two original routes from the first point. It ignores manual corrections, the chosen base, support masks and scores. The key records the assignment. Someone familiar with the public comparison might recognize a method, so this is not guaranteed blinding.

- Page 1 cuts the volume along the line from the marked point to the chosen site in the grid plane. Each horizontal row runs parallel to the depth axis. The first pair shows the same oblique section without and with both paths. The white cross marks the start and the pink tabs mark the row in question. Three nearby reslices give context.
- Pages 2 and 3 follow the paths in two orthogonal series of native sections. Each series has nine slices. If the two sites have nearly the same slice coordinate, the range is expanded to nine adjacent slices. Both routes use the same contrast. The paths can hide each other at coincident locations.

Only the two projected coordinates select the end row. Neither the crosshair depth nor a mark at that location chooses a winner. A useful answer identifies a material feature that continues along one path from the starting side of the sheet. If neither candidate is convincing, stop the proposed extension until another mark resolves it.

The numerical check parsed the PDF object table and all image lengths, recovered the rendered rasters and matched all 18 native sections point by point to their corresponding CT slices after display scaling. The PDF has no scripts or links to external images. Poppler also rendered all three pages of a synthetic example.

## Checks and credit

The JavaScript fetcher and both tracers ran on live S3 data for both presets under Node. The two SHA-256 digests below cover the complete 128³ uint8 crops, ZYX order. In a local Chromium page we replayed cached public S3 responses for both 841 and 1447. Both crops matched independent NumPy reconstruction byte for byte. Each export contained 1,024 finite vertices inside the crop, zero error at the seed and the original volume ID. We imported the exported grids into [VC3D adbc99a](ink-focus.md#edit-in-vc3d) over partial copies of the original scans. Re-export preserved all 2,048 vertices exactly. The direct S3 connection of the test browser was unavailable. Browser network policies may differ.

```text
0055bef65b92ad8a1d31b8b7f7e90fca96316718a3f13bbdf65c0b3e32fe4581  PHerc0841
5a24b87229942a2f6b1eeb149b141846f207c700bdb548988e9ddaa13b1d0682  PHerc1447
```

Run `node recto/winding/test-focus.mjs` for the [offline integration test](test-focus.mjs) with synthetic data. It checks all 2,097,152 voxels across eight blocks, scale conversion, bounds, cancellation, and native TIFXYZ coordinates. [CT credits](../../DATA_SOURCES.md#native-scans) · [Public CT terms](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/LICENSE.txt). Keep attribution and CC BY-NC 4.0 with derived surfaces.

We ran the embedded computation on all eight pinned NPZs in JavaScript. The test used stand-ins for browser events, canvas, compression streams, workers and downloads. It compared the original grids, four fitting modes after simulated marks, scores, saved volume IDs and all XYZ values read back from TIFF. We separately opened the released HTML in offline headless Chromium with a synthetic 128³ stack of curved layers. We tested the file picker, tracing, disagreement prompts, adding and undoing marks, switching estimates and both downloads. We verified zero HTTP requests and page errors, all three TIFF dimensions and data types, the translated seed, volume binding and the three-page PDF. The separate VC3D check above covers the two real Focus presets. Usability with an annotator remains unmeasured. For the independent command-line comparison use [these commands](point-128.md#reproduce).

Point Patch is MIT. The comparison adapts [Zeel Patel's One Point](one-point-license.md). Samples come from [Kaymue-commits](https://github.com/Kaymue-commits/vesuvius-open-3d-ink-9um/tree/a6a2fde03cc93919e2978b3aa48a00f935891a20/data/samples), Vesuvius Challenge Open Data, the scanning and annotation teams, C. Thomas and S. Chicoineau. The original CT, model-assisted labels and their derivatives carry [CC BY-NC 4.0](https://github.com/Kaymue-commits/vesuvius-open-3d-ink-9um/blob/a6a2fde03cc93919e2978b3aa48a00f935891a20/DATA_LICENSE.md) terms. The viewer contains no sample arrays.
