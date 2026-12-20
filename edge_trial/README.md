# A two-curve check on PHerc0211

Can a method recover the 12 × 24 cells between two sparsely sampled curves? This is one cache-selected diagnostic on a published segmentation. It does not evaluate an interactive VC3D workflow or establish sheet identity.

## Replay on Linux x86-64

Use this repository's editable installation from its root. The optional CLI comparison uses a trusted local extraction of [VC3D Stable](https://github.com/ScrollPrize/villa/releases/tag/stable), file `VC3D-f7756c7-2026-11-03-linux-x86_64.AppImage`. The tag moves. Verify the AppImage SHA-256 `17d9f2649c5f42b76c39e4e09ec87412002f505577e48400693c477b581e9c05` before extracting it with `--appimage-extract`. The wrapper checks the launcher and both tool binaries against [sha256.json](sha256.json).

```bash
python -m pip install -e .
python -m edge_trial.replay --prepare --fetch --cache cache --out output/prompt
scroll-layers span --anchors output/prompt/small.json --cache cache --out output/small
export VC3D_APPRUN=/path/to/squashfs-root/AppRun
python -m edge_trial.replay --cache cache --surface output/small --out output/edge
```

Use new output directories. Omit `--fetch` for offline use. It authorizes missing public inputs only, about 180 MiB of native CT plus metadata and four small reference files. Both preparation and replay check SHA-256 for all 90 uncompressed 128³ blocks and the four files. The cache uses `PublicScan` under `cache/volumes/` and the reference under `cache/reference/PHerc0211/20261028201525-on-20250821151803-9.362um.tifxyz/`. Preparation writes the 18 anchors in `small.json` and the absolute interpolated TIFXYZ in `guide/`. Replay accepts `--apprun` in place of the environment variable. Omit `--surface` to skip scoring Span.

## What is compared

The two zero-based rows are 58 and 70, with columns 124 through 148 every third point. The interval was the only one with complete local CT coverage among 24-cell intervals starting at column 4 and stepping by 24 through column 295, with a 96-voxel margin. Both seeds come from a natural cubic spline along each curve and linear interpolation between them. The 13 × 25 control grid has nominal pitch 20 voxels. Interior reference rows enter only scoring.

- VC3D sees a temporary symlinked level-zero OME-Zarr crop with XYZ origin (3072, 3840, 8576) and ZYX shape (640, 384, 768). The pinned `vc_extend_edge --help` explicitly allows CT for `--normals-volume`. The tool estimates sheet normals from the structure tensor.
- `vc_objrefine` receives the full control and `scale_group=0`. It can move both curves. The separate `refine_pinned` control restores their positions.
- `vc_extend_edge` starts with the first two or last two control rows. It grows five cells twice, using projection or midpoint streamline with a four-voxel internal step. The four `*_raw` outputs contain 12 × 25 vertices and at most 264 cells. The `*_joined` controls attach the known opposite guide. Each `*_blend` averages the two joined surfaces using down and up weights 1−r/12 and r/12 at row r, retaining only jointly valid vertices. These controls are postprocessing outside VC3D.
- Span uses its own CT window and the same anchors. Supply its 13 × 25 absolute TIFXYZ with `--surface`. This trial provides no manual corrections.

`report.json` counts all 288 reference cell centers within four native voxels of the predicted bilinear surface with oriented normal cosine ≥0.8. The reverse count queries each complete predicted cell center against the reference, with distances ≥8 counted as distant. Nonregular faces are flagged and retained. The middle check restricts query rows to 2 through 9 and searches the full opposing surface. `grids.npz` stores absolute float32 XYZ, with −1 for missing points. The report's `first_row` gives the local row offset, one for upward raw walks and zero otherwise.

## Sources and terms

[PHerc0211](https://scrollprize.org/data_browser/PHerc0211), native scan 20250821151803 at 9.362 µm and public segment `20261028201525-crop1711-lines123-v9`, Vesuvius Challenge. See [scan credits](../DATA_SOURCES.md), [source terms](https://scrollprize.org/data#licenses) and [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). Processing includes cropping, sparse sampling, surface prediction and distance measurements. The original wrapper is [MIT licensed](../LICENSE). [Villa](https://github.com/ScrollPrize/villa/tree/f7756c7) is MIT licensed, copyright 2024 Vesuvius Challenge. Bundled dependencies retain their own licenses. No upstream binaries, source code, reference mesh or CT are redistributed here.
