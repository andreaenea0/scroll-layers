# Follow a layer in a local browser

**[Download Point Patch](https://github.com/andreaenea0/scroll-layers/raw/refs/heads/main/recto/winding/point-patch.html)** · [Source](point-patch.html) · [One-point results](point-128-results.md) · [Additional marks](point-marks-results.md)

Save the single HTML file and open it locally in a current desktop browser. If GitHub shows the code, use **Download raw file**. There is no server, installation, model or account. Computation runs on your CPU. Choosing a sample sends a request to the pinned public GitHub repository. You can also disconnect from the network and open an existing file.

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

We ran the embedded computation on all eight pinned NPZs in JavaScript. The test used stand-ins for browser events, canvas, compression streams, workers and downloads. It compared the original grids, four fitting modes after simulated marks, scores, saved volume IDs and all XYZ values read back from TIFF. We separately opened the released HTML in offline headless Chromium with a synthetic 128³ stack of curved layers. We tested the file picker, tracing, disagreement prompts, adding and undoing marks, switching estimates and both downloads. We verified zero HTTP requests and page errors, all three TIFF dimensions and data types, the translated seed, volume binding and the three-page PDF. Import of these specific files in VC3D and usability with an annotator remain untested. For the independent command-line comparison use [these commands](point-128.md#reproduce).

Point Patch is MIT. The comparison adapts [Zeel Patel's One Point](one-point-license.md). Samples come from [Kaymue-commits](https://github.com/Kaymue-commits/vesuvius-open-3d-ink-9um/tree/a6a2fde03cc93919e2978b3aa48a00f935891a20/data/samples), Vesuvius Challenge Open Data, the scanning and annotation teams, C. Thomas and S. Chicoineau. The original CT, model-assisted labels and their derivatives carry [CC BY-NC 4.0](https://github.com/Kaymue-commits/vesuvius-open-3d-ink-9um/blob/a6a2fde03cc93919e2978b3aa48a00f935891a20/DATA_LICENSE.md) terms. The viewer contains no sample arrays.
