# Move a marker and refit the sheet

Use `draft` when you can identify corresponding landmarks and expect to correct some of the intervening surface. It creates an editable TIFXYZ and a short list of native XYZ positions. Inspect the same winding in several adjacent CT slices before moving a marker. If the starting landmarks are on different windings, correct them and start a fresh draft.

## Replay the PHerc0800 example

From an [installed checkout](../README.md#try-it-on-real-ct), run the actual `draft` and `revise` commands through this example. Allow disk space and time for a large set of native CT tiles on first use. Both the public reference and level-zero scan are needed. The reference supplies the 36 initial marks, simulated edits and final evaluation. Only the marks and CT enter the first fit. Each new destination must be absent.

```bash
python -m pip install -e '.[review]'
python -m bench.edit_example --cache cache --fetch --support compact --out output/review
python -m bench.edit_panels --cache cache --fetch --run output/review --out output/detail.png
```

Open `output/review/initial/surface.tifxyz` and `output/review/revised/surface.tifxyz` in the same native acquisition, `20250521135224`. Compare the first list in `initial/inspect.json` with `edited.json`. The latter simulates a reviewer who knows the public surface. `revised/inspect.json` contains a **new** set of markers for the next round.

![Largest simulated correction on PHerc0800, with identical XY planes underneath](../evidence/PHerc0800-review-detail.png)

The crop is centered where possible at the largest requested move, 12.5 voxels. The four short arcs show the same grid index. The XY line is each mesh's intersection with the native slice closest to the moved position. The surface images use bilinear XYZ interpolation and sample CT at the resulting positions. All three columns use one grayscale window. [Sources and alterations](../DATA_SOURCES.md).

| PHerc0800, 60 × 60 cells | Reference hits | Reverse matches / proposals | Distant faces | Largest distant component |
|---|---:|---:|---:|---:|
| Cubic fit | 2,007 / 3,600 | 2,031 / 3,600 | 801 | 223 |
| Strict draft | 3,194 / 3,600 | 3,187 / 3,590 | 61 | 59 |
| Strict revision | 3,265 / 3,600 | 3,259 / 3,590 | 7 | 5 |
| Compact draft | 3,198 / 3,600 | 3,191 / 3,596 | 61 | 59 |
| Compact revision | 3,269 / 3,600 | 3,263 / 3,596 | 7 | 5 |

In the compact example, the simulation inspected 16 positions and moved eight. All eight survived. The changes gained 91 reference hits and lost 20. The largest connected group of matched reference cells grew from 0.956 to 0.980 cm². None of the 36 guide positions moved. Both examples measure one previously studied crop. They share the same reference. A hit requires distance at most four native voxels and a normal cosine of at least 0.8. A distant face is at least eight native voxels from the target.

[Strict results](../evidence/revised/edit-0800-strict.json) · [Compact results](../evidence/revised/edit-0800-compact.json) · [Twelve-region study](regions.md)

## Edit your own draft

1. Prepare [sparse landmarks](lattice.md) in native XYZ, or use [corresponding curves](spans.md) and change `--fit lattice` to `--fit register`. Select the correct volume ID. The example below uses PHerc0800. Both commands take a local native Zarr volume or uint8 ZYX array in a `.npy` file. For a public URL use `--volume URL --cache cache --fetch` on first use and keep the original URL in subsequent revisions.
2. Run the draft command and keep the entire directory intact.
3. In a separate VC3D workspace, import **a copy** of `pass0/inspect.json`. Move the uncertain points onto verified positions. Preserve all points, their numeric IDs, the collection UUID and coordinate declaration when saving `moved.json`. For point objects in a native database, use the draft-aware packaging command below. If a third-party tool changes identifiers, transfer only the corrected XYZ values to their verified `points[id].p` entries in a copy of the original file. Never infer correspondence from a sorted list of positions.
4. Run the revision command. Compare both surfaces with the original CT. Read the `retained` flag on each edit. A rejected edit can indicate inadequate CT, difficult geometry or a wrong winding. Keep the last accepted folder until you have checked the new surface.

```bash
scroll-layers draft --fit lattice --anchors marks.json --volume scan.zarr \
  --volume-id 20250521135224 --support strict --budget 16 --policy mixed --out pass0
scroll-layers revise --draft pass0 --edited moved.json --volume scan.zarr \
  --volume-id 20250521135224 --out pass1
```

For another iteration, start with `pass1/inspect.json` and pass `--draft pass1`. Every revision refers to its predecessor by surface UUID. The original fixed landmarks and previously moved positions remain fixed in the working grid. Reverting consists of reopening the earlier directory. The CT window digests are rechecked before editing. A different acquisition, an incompatible point collection, inconsistent geometry or an unchanged list causes an error. If there are no eligible markers the draft omits `inspect.json`. An empty surface returns exit code 3.

**Use only `surface.tifxyz` for the proposed geometry.** The internal `working.npz` also contains rejected positions for refitting. Keep it together with `draft.json` for reproducibility. Importing the complete working grid as a surface would reintroduce rejected cells.

## What the flags mean

- `--support strict` rejects a probe if any contributing native corner is zero. `compact` is an explicit assumption that a tiny fully enclosed cluster of zeros can be clipped signal. It requires a 26-connected cluster of at most 128 voxels with a bounded extent and no contact with the CT window edge. A fully unobserved block cannot pass. This mode still tests contrast and mesh attachment. It can admit more distant faces. Use strict when the source's clipping behavior is unknown. Neither policy synthesizes CT values.
- `--policy mixed` alternates a position chosen by local disagreement and distance with a farthest available position. `uniform` uses farthest positions throughout. `risk` always accounts for disagreement. `--budget` is the maximum size of the list, from 1 to 64. Review scores express uncertainty under this solver and have no probability calibration.
- Corrections propagate by a compact radial basis solve with zero displacement constraints on fixed sites. A smooth taper takes the displacement to zero within nine mesh pitches in the grid. A requested move over 32 native voxels is refused. Refit from better landmarks for a larger shift. Revisions check the CT, cell shape, orientation and attachment again and cannot turn a previously rejected vertex into an accepted vertex.

## Move the review through a VC object store

Follow the [native tool build](vc3d.md). Use `--draft` to preserve review identity and point order in a new database. This path requires that the original draft declared a volume ID. Keep the printed `review_uuid` for the export.

```bash
scroll-layers vc3d-store --bin "$VC_OBJECT_BIN" --volume-id 20250521135224 \
  --draft pass0 --out review.vcobj
```

After editing the point positions in the review workspace, export that collection with the official exporter. Replace `REVIEW_UUID` with the printed value. Keep the original marker set and the coordinate frame intact. Use a fresh output name.

```bash
"$VC_OBJECT_BIN/vc_object_export" --db review.vcobj --uuid REVIEW_UUID --output moved.json
scroll-layers revise --draft pass0 --edited moved.json --volume scan.zarr \
  --volume-id 20250521135224 --out pass1
```

You can exercise the interchange on the PHerc0800 simulation. This checks three native stores. It packages and exports the first collection, simulates the eight edits, ingests and exports the changed collection, then fits and packages the revised proposal.

```bash
python -m bench.edit_store --bin "$VC_OBJECT_BIN" --cache cache --run output/review
```

The two revisions from direct JSON and the native exports matched **element for element** in XYZ, mask, fixed positions and interpolated prior. The native tools recovered 3,720 vertices, 3,596 faces and all 16 markers on the new surface. Each fresh revision gets a new review UUID, preventing reapplication of an old collection. This checks the command-line data path. We have no timed human annotation results or GUI usability study.
