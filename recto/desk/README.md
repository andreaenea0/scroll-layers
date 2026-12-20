# Review a papyrus edge in the browser

**[Download Scroll Layers for desktop Chrome or Edge](https://raw.githubusercontent.com/andreaenea0/scroll-layers/main/examples/Scroll-Layers.zip)** · 434 KiB · [Source](build.cjs)

Extract the ZIP and open `Scroll-Layers.html` in your browser. The correction runs in a local worker. You can try it without VC3D, a local web server or a model download. Keep an internet connection for the public CT blocks.

## Try a known failure

1. Choose **Fetch CT & run example**. The first run reads about 64 MiB from the Vesuvius Challenge bucket. It fits the [real PHerc. 139 example](../fixtures/README.md) from the two input grids.
2. The first view starts at the largest displacement. Toggle **Show traces** to see the raw native CT alone. The warm line follows the original proposal. Green shows the review copy. Step through neighboring slices and switch to XZ or YZ. All three views now share one native XYZ center. **Recenter** or a new site resets all offsets. The coordinate in the downloaded report always describes the original review site.
3. Move through the list of up to eight separated sites. These sites are ranked by movement. They can draw attention to a large change, but cannot flag every error. Follow the layer from the approved edge and check the far end even where both traces agree.
4. Save the **review ZIP**. It contains a separate `review.tifxyz` folder and `result.json` with the focus coordinates in native XYZ, displacement statistics and a SHA-256 digest of the final float32 coordinates.

The two input grids have fixed digests. The replay checks every adjusted XYZ component against the command-line result. The demo uses calibration mode. Its geometric score rose from 71.02 to 96.14 on this example. The example informed development. For an independent check of location choice see the [20 additional windows](../spatial.md).

## Use your own extension

Choose **Your snapshots**. Match the scan and the grid edge, then select the two exported TIFXYZ directories in time order. The first holds approved coordinates, the second includes a new walk. Pick the directories that directly contain `meta.json` and the three coordinate TIFFs. The folder picker can show a generic upload confirmation. The app reads the selected files in the tab.

- Use **Persistent** for a fine-grid GrowPatch proposal. It keeps a depth shift farther from the join when nearby estimates agree. **Calibrate** damps the adjustment with distance.
- On the coarser native grid [13 of 25 FoldBridge extensions](../field.md#results) lost accuracy at a two-voxel tolerance with Persistent. Keep the original and inspect the new copy.
- Check the [input format, masks, grid directions and VC3D export commands](../native.md). Approved coordinates must match exactly. Cropping or moving old points prevents registration. Short, unsupported or excluded parts can be skipped. Derived TIFF attributes may need refreshing after the geometry changes.
- Load the extracted copy separately in VC3D. **Copy XYZ** copies the center of the displayed section. Paste it into the focus tool. Verify the active slice and orientation at native resolution in VC3D, since existing view offsets may remain. An already wrong winding can remain wrong. A depth change alone does not establish improved [ink recognition](../reading.md).

The selected files stay local. The worker sends GET requests for public CT metadata and numeric block indices to `vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com`. This reveals the approximate area and the network address of the requester. The two versions use the same unfiltered native CT slice and intensity window. Browsing new locations can fetch more blocks. For large scans or reuse without a network connection, use the [CLI with a cache](../native.md).

## Rebuild or test

Run this from the repository root with Node.js 20+ and a new output directory.

```sh
node recto/desk/build.cjs out-browser
```

The [builder](build.cjs) bundles the same [registration and fitting code](../changes.cjs) and TIFF adapters as the command line. The ZIP is deterministic. Its SHA-256 here is `833bf4bc5a60b3c139c9103ec9d854495c8513363902d10144526368ac39e32b`. The app needs no npm packages.

### Check a moved section

In the [earlier viewer](https://github.com/andreaenea0/scroll-layers/tree/ce1b0dbcb68dcb0fce10a2bf3deaf4667cb767d8/recto/desk), stepping from Z = 5762 to Z = 5763 left **Copy XYZ** at 4209, 4547, 5762. Switching planes also reset the depth. The current viewer takes its coordinates from the completed CT slice and disables copying during loading.

On the real example in Chromium 153, the clipboard value matched the displayed center in 7 of 10 views before this fix and 10 of 10 after. The intended point survived the navigation sequence in 4 of 10 views before and 10 of 10 after. The test captures the argument to the clipboard API in an isolated page and checks the raw center voxel after each change of plane. It does not automate VC3D. Neither the fitted coordinates nor the downloaded review site changes with navigation.

The optional [end-to-end test](smoke.cjs) needs Playwright with Chromium available to Node. It checks the public replay, local folder selection, all three section planes, trace toggling, ZIP download and cancellation. The first command below also creates the two input folders for that test.

```sh
node recto/demo.cjs out-reference --fetch
node recto/desk/smoke.cjs out-browser out-reference browser-review.zip
node recto/desk/check.cjs out-reference/after/refined.tifxyz
```

The last command regenerates [the rounding check](check.json). A [one-bit rounding choice](check.cjs) per component lets the demo verify a digest with a maximum per-component error below 0.003 voxel across JS engines. It is used after fitting. On Chromium 153 the largest difference from the Node 22 example was 0.00048828125 voxel. All 1,600 approved points were bit-identical. The browser's two input modes produced identical coordinates. The [VC3D converter](https://github.com/ScrollPrize/villa/tree/728f25be9a086c530cfaed82836b3da0036dc1db) with `--keep=100 --no-inpaint` read the downloaded copy as 3,200 vertices and 6,162 triangles.

Software is [MIT](../../LICENSE). The miniature input, numerical check and CT panels are derived from Vesuvius Challenge data and the RectoLocalScrollSolvers comparison. They are subject to [CC BY-NC 4.0 and the data credits](../../DATA_SOURCES.md).
