# Work with VC3D objects

The shortest route starts with XY marks. Convert ordered point collections into guides, grow the sheet in CT and give a reviewer the proposed surface together with markers on its uncertain parts. Existing stores are never opened by the packaging command. Keep your work in a separate review workspace until you have checked the sheet.

For a prepared store with no build step, [open the PHerc. 211 example](review.md#open-both-objects-from-one-file) in a separate project on its original level-zero CT.

## Try a complete interchange on PHerc0800

Start from the repository root with a Python environment set up per the [quick start](../README.md). For optional `.vcobj` exchange, install the TIFF LZW decoder and build the two [upstream tools](https://github.com/ScrollPrize/villa/tree/01e218ad228c9c40e7213dc512317d01f13e5085/vc_object_store) with the adapters enabled. We tested the tools at revision `01e218ad228c9c40e7213dc512317d01f13e5085`. They are separate from the GUI. Follow upstream instructions for the native dependencies. The paths in this example assume a neighboring Villa checkout.

```bash
python -m pip install -e '.[vc3d]'
cmake -S ../villa/vc_object_store -B ../villa/build-store \
  -DVC_OBJECT_STORE_BUILD_TOOLS=ON -DVC_OBJECT_STORE_BUILD_ADAPTERS=ON \
  -DVC_OBJECT_STORE_BUILD_TESTS=OFF -DVC_OBJECT_STORE_BUILD_SERVER=OFF \
  -DVC_OBJECT_STORE_BUILD_LINKING=OFF -DVC_OBJECT_STORE_BUILD_PYTHON=OFF \
  -DVC_READER_BUILD_EXAMPLES=OFF -DVC_READER_ENABLE_CUDA=OFF
cmake --build ../villa/build-store --target vc_object_ingest vc_object_export
export VC_OBJECT_BIN="$(cd ../villa/build-store/bin && pwd)"
python -m unittest tests.test_store tests.test_frames
python -m bench.click_example --cache cache --fetch --out output/clicks
scroll-layers vc3d-store --bin "$VC_OBJECT_BIN" --volume-id 20250521135224 \
  --surface output/clicks/proposed.tifxyz --review-points output/clicks/review.json \
  --out output/review.vcobj
```

Pass a trusted executable directory. The packaging step invokes the specified programs directly. The example uses 18 positions from a public mesh to simulate two corresponding rows of clicks. It produces a separate TIFXYZ, a point file and a JSON summary with tile priorities. On the source volume we recovered **325 vertices, 288 faces and all seven review coordinates** after native ingestion and export. A second PHerc0800 file produced from a 6 × 6 sparse input preserved 3,708 vertices and 3,574 faces. These are native file round trips. No GUI interaction, manual tracing accuracy or annotation time was measured.

The CLI reports `surface_uuid` and `review_uuid` for retrieving individual objects. For example, after assigning the reported UUIDs to shell variables, you can reproduce the independent native exports.

```bash
"$VC_OBJECT_BIN/vc_object_export" --db output/review.vcobj \
  --uuid "$SURFACE_UUID" --output output/roundtrip.tifxyz
"$VC_OBJECT_BIN/vc_object_export" --db output/review.vcobj \
  --uuid "$REVIEW_UUID" --output output/roundtrip.json
```

## Start with your own point objects

Export one collection per curve with `vc_object_export`. Use corresponding positions in the same order within each row. Here each of three files contains **one** collection with six positions, about 240 voxels apart along a single winding. Collection IDs may repeat across files. The explicit volume ID is the same in all three. For this example the volume is the native PHerc0800 scan above.

```bash
scroll-layers points --exports row1.json row2.json row3.json --rows 0 12 24 \
  --volume-id 20250521135224 --lattice --out input.json
scroll-layers span --anchors input.json --fit lattice --volume-id 20250521135224 \
  --volume scan.zarr --out sheet.tifxyz --review-points inspect.json --review-percent 20
scroll-layers vc3d-store --bin "$VC_OBJECT_BIN" --volume-id 20250521135224 \
  --surface sheet.tifxyz --review-points inspect.json --out suggestion.vcobj
```

Use `--reverse 2` to reverse the second file if needed. With `--exports`, reversal refers to **one-based file position**. With [a single v1 document](points.md) it refers to the numeric collection ID. For more frequent clicks, omit `--lattice` and specify `--stride 3` for marks about 60 voxels apart. Select `--fit register` then.

### Coordinate checks

- Look up `samples.<scroll>.volumes.<volume>.id` in the [public catalog](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/metadata.json). Use that string verbatim. On PHerc0800 the volume ID is `20250521135224` and the parent scan ID is `20250510225703`. A single scan can have multiple reconstructions with different frames.
- In the [VC object convention](https://github.com/ScrollPrize/villa/blob/01e218ad228c9c40e7213dc512317d01f13e5085/vc_object_store/docs/transforms.md#volume-identity-and-coordinate-scale), stored XYZ equals native XYZ multiplied by `scale_factor`. If a necessary field is missing from an export, supply it explicitly with `--volume-id` or `--units-per-voxel`. Only use the latter if every selected file uses that same factor. Known conflicts are errors. Native outputs use factor 1. The separate mesh field `scale` describes reciprocal sample pitch.
- The user must confirm that the selected CT volume actually matches the declared ID. Local filenames, matching array shapes and voxel size cannot establish a volume's identity. No registration between acquisitions happens here.
- The marker file targets existing vertices and preserves the queue order in its numeric point IDs. The markers give inspection priority. The person examining the sheet decides whether to accept or correct it.

### Scope of packaging

Use `vc3d-store --surface` for a fresh proposal and, optionally, one unedited review file from `span`. Use [the `--draft` workflow](edits.md#move-the-review-through-a-vc-object-store) to move a correctable draft through the native object tools and back into `revise`. It checks float32 XYZ, the complete 0/255 vertex mask, -1 sentinels, frame and marker membership. The surface always gets a new UUID. With `--draft` the tool checks the original draft, all marker positions and IDs and preserves that draft's review UUID. With `--surface` the marker collection gets a fresh UUID. It writes only the geometry, coordinate context, scale, area, optional voxel size and standardized review points. It rejects extra channels. Keep the original TIFXYZ and JSON for source fingerprints and experiment metadata.

The command stages a new store with [vc_object_ingest](https://github.com/ScrollPrize/villa/blob/01e218ad228c9c40e7213dc512317d01f13e5085/vc_object_store/docs/ingestion.md), discards its temporary inputs and reopens the database alone through `vc_object_export`. It compares all valid positions, the exact validity mask, pitch, volume ID, coordinate factor and marker IDs and locations. Existing destination files and adjacent SQLite sidecars cause refusal. Publication uses a no-overwrite hard link where supported. On mounts without hard links, an exclusive file copy can be visible while in progress. Wait for successful exit and the reported SHA-256 before opening the file. If copying is interrupted, discard the partial output and retry with a new filename.
