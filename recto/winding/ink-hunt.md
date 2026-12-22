# From unmarked CT to three proposed papyrus surfaces

Choose a volume around a region of interest. **Ink Hunt** searches its whole depth for groups of responses that follow one sheet. It produces up to three editable TIFXYZ grids, with no seed point, input mesh, labels, winding number or scroll axis. [Ink Cube](ink-cube.md) supplies the evidence. [Ink Trace](ink-trace.md) follows the material. The output is a shortlist to inspect in XY. It can include another layer or a response from the wrong side of a sheet.

[Reread each proposed surface with Reader V4](ink-first.md) · [55-crop results](ink-hunt-results.md) · [PHerc. 139 on CubeInk](ink-hunt-139-results.md) · [Open all three surfaces with the CT and ink in VC3D](ink-store.md) · [Implementation](ink_hunt.py) · [Evaluation](ink_hunt_test.py) · [Credits and licenses](../../DATA_SOURCES.md)

## Local use

Follow the [reader setup](ink-cube.md#quick-check-on-pherc-841) first. Use the same frozen Argus v3 checkpoint and a new output directory. With a 256³ uint8 ZYX NumPy file, coordinates start at zero by default.

```sh
python3 -m recto.winding.ink_hunt cube.npy candidates --weights cache/argus-v3.pth --fetch-weights
```

For a local full scan, provide a uint8 ZYX array or a Zarr group with array `0`. Set the native ZYX origin of a 256³ context. The following is the example context for PHerc. 841, scan 20250821151531. The optional `--review` takes the voxel pitch in micrometers and adds the 3D score and original CT as a local [review folder](ink-cube.md#inspect-an-ome-zarr-volume-and-mark-locations-in-vc3d).

```sh
python3 -m recto.winding.ink_hunt scan.zarr candidates \
    --origin-zyx 14208 4032 3456 --volume-id 20250821151531 \
    --weights cache/argus-v3.pth --review 9.366
```

For an input that is already 256³, `--origin-zyx` only offsets the exported coordinates. Import the `rank-*.tifxyz` folders into a separate VC3D project that uses the **native scan**. The optional review is cropped. Its local voxel indices run from 0 to 255. Each `candidates.json` row identifies the rank, chosen XYZ point, grid dimensions and number of vertices and complete quads. A failed trace occupies its rank with a null path. There can be fewer than three modes. For a known seed use [Ink Trace](ink-trace.md) directly.

The PHerc. 841 command ran in 192 seconds with one reader thread on a shared CPU including the dense review. It wrote three TIFXYZ grids containing 19,952, 20,507 and 14,787 quads. We read all three back, checked valid counts and bounds, and checked all 16,777,216 CT values in the review against the earlier demo. This is an export check only.

## Why pool along a sheet?

The largest isolated score can be a single strong stroke on another layer. We sample the axis-free reader surfaces at pitch four after smoothing in their own coordinates. Each response casts a vote for its depth in the slower-varying chart used for tracing. We use its squared score and a Gaussian weight around the center of the cube with a standard deviation of 76 voxels. We discard a rim of 16 voxels and scores below 26/254 after quantization. We smooth the depth histogram at scale three, take local modes first and enforce a separation of at least 12 depth units. For each choice we move a nearby strong response to the selected depth and trace the connected surface there.

## Fixed transfer test

This is **retrieval in a selected box**. The evaluation boxes are known to contain ink on one reference sheet. Other sheets can contain real ink too, and we lack labels for all of them. A missed reference is a retrieval failure. It cannot be counted as a false ink detection. The benchmark gives no estimate of the success rate on arbitrary empty volumes.

Use the [same 16 development and 55 transfer contexts](ink-trace.md#fixed-transfer-check), including the exact same reference positions. Each method sees a raw cube without the click that defined the scoring annulus. We have seen the click-based results and the Ink Cube benchmarks for these scrolls. Reader inference can run and be cached ahead of this evaluation. We fix the candidate selection and tests below before measuring automatic retrieval on the 55.

1. Give each method at most three grids per context. Use the same axis-free chart, pitch and tracing algorithm. **Center** uses the center and two points 48 voxels away in opposite directions along the chart normal. **Peak** ranks individual responses. **Weighted** ranks individual responses with the exact same weights as voting. Both apply the same depth separation and mark-placement procedure. **Vote** uses the pooled histogram.
2. **Primary outcome.** Count the 21,139 ink positions in the transfer set within four voxels of at least one of the first three grids. Require more hits with Vote than with each control. A missing grid contributes no hits. Count each comparison at most once per method. Report all four segments, all three distance thresholds (two, four, eight voxels), a single proposal, blank locations, and the total number of exported quads. Grids can vary in area.
3. To reveal fragmentation, report the best **single** grid among the three for each context, selected retrospectively by ink hits at four voxels. Count the contexts where one grid covers at least half the ink. Overlapping positions and crops cannot be treated as independent.
4. We tried several powers, distance weights and depth smoothing settings on PHerc. 841 w00. The selected rule retrieved 2,442 of 5,872 ink positions within four voxels on that development set with three grids. Center retrieved 1,287, Peak 877 and Weighted 1,273. With **one** grid Center led with 793 against 348, 83 and 0 for Vote, Peak and Weighted respectively.

```sh
python3 -m recto.winding.ink_hunt_test cache --weights cache/argus-v3.pth \
    --case 1 2 58 60 --fetch
```

Add case 0 for development. The command emits one JSON record per method and crop. The triples under `ink1`, `ink3`, `blank1` and `blank3` are cumulative counts within two, four and eight voxels for the first one or three proposals. `best_ink4` is the retrospective single-grid count.
