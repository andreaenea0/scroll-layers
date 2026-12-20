# From VC3D clicks to a CT-guided surface

Use this route if there is no surface to start from. In the native scan, mark at least two curves on the **same side of one winding**. Save each one as a separate point collection in the VC3D version 1 JSON file. Work in native XYZ voxels. Keep the two ends of each trace aligned with the ends of the next trace. Do not mix point sets across registrations or levels.

For one exported JSON file per object, explicit coordinates or a new standalone `.vcobj` file, see [VC3D object exchange](vc3d.md).

List the numeric collection IDs in the file.

```bash
scroll-layers points --file clicks.json --list
```

## With corresponding clicks

Suppose collections 8, 2 and 11 run along the sheet. Each has 21 corresponding clicks at about 60 voxels of arc apart, including the endpoints. The distance across each gap is roughly 240 voxels along the sheet. Each output cell is nominally 20 voxels, so use row indices 0, 12 and 24. If collection 2 was drawn in the opposite direction, reverse just that one.

```bash
scroll-layers points --file clicks.json --ids 8 2 11 --rows 0 12 24 \
  --reverse 2 --stride 3 --out curves.json
scroll-layers span --anchors curves.json --volume scan.zarr --fit register \
  --out proposed.tifxyz
```

The example produces a grid of 25 × 61 sites from 63 clicks. Accepted positions can have gaps. Inspect XY intersections, fiber continuity and the far side of the sheet before merging. All input collections remain unchanged.

Each ID corresponds to one row, in command-line order. Points follow the VC3D overlay order of creation time then numeric ID. Missing timestamps count as zero. Check the displayed order, especially if a point was deleted and replaced. A reversal check catches some mismatches. Sheet identity and point correspondence still require human judgment.

- Rows can differ by 2 through 16 cells. Use a spacing near 12 cells to match the study, or add guide rows around sharp creases.
- Use `--stride 1`, `2` or `3` for uniform click spacings near 20, 40 or 60 voxels. Use `--cols 0 3 6 8` for explicit indices when the last step is shorter.
- The converter reads the JSON file locally. It writes rows, columns and native XYZ, preserving a confirmed volume ID and native coordinate scale when available. Select the corresponding CT explicitly with `--volume`. Public CT also requires `--cache` and needs `--fetch` to download missing data.
- For local Zarr, install `python -m pip install -e '.[zarr]'` in the checkout. The volume uses ZYX array order and uint8 intensities.

For a regular grid with widely spaced clicks in both directions, use [sparse lattice input](lattice.md). For movable review points, follow [the revision workflow](edits.md).

## With unevenly sampled polylines

Use this only when equal fractions of distance along neighboring traces correspond. Choose a width in **cells**, approximately the curve length divided by 20. The example uses traces roughly 1,200 voxels long. Each source trace may have a different number of points.

```bash
scroll-layers points --file clicks.json --ids 8 2 11 --rows 0 12 24 \
  --reverse 2 --resample 60 --out interpolated-curves.json
```

This interpolates piecewise linearly at equal fractions of arc. Only endpoints are guaranteed to coincide with the original clicks. The software rejects consecutive points farther than 102 voxels apart and implausible lengths. Avoid interpolation over sharp bends. This option has a different error model from the matched-click study.

## Try a round trip with public guides

Run from the checkout. These are isolated samples of a known PHerc0800 surface. No missing coordinates are filled by this conversion.

```bash
python -c 'import json, pathlib; p=pathlib.Path("regions/first/guides.json"); print(json.dumps(json.loads(p.read_bytes())["0800-small"]))' > example-curves.json
scroll-layers export-points --anchors example-curves.json --out example-points.json
scroll-layers points --file example-points.json --ids 1 2 3 4 5 6 \
  --rows 0 12 24 36 48 60 --out converted.json
python -c 'from scroll_layers.span import Guides; assert Guides.read("converted.json").digest() == Guides.read("example-curves.json").digest()'
```

**Use a separate workspace for viewing exported collections.** Loading a collection file in VC3D can replace existing annotations. The exporter creates fresh collection and point IDs. It does not merge documents, preserve existing annotation metadata, or write a VC3D object store.

The format follows [PointCollections.cpp](https://github.com/ScrollPrize/villa/blob/728f25be9a086c530cfaed82836b3da0036dc1db/volume-cartographer/core/src/PointCollections.cpp) and [PointsOverlayController.cpp](https://github.com/ScrollPrize/villa/blob/728f25be9a086c530cfaed82836b3da0036dc1db/volume-cartographer/apps/VC3D/overlays/PointsOverlayController.cpp). Tests exercise the Python converter on 2,429 guide points from 13 public cases and compare decoded landmark hashes. The viewer itself may round coordinates to float32. These checks cover file conversion. They do not measure hand tracing accuracy.
