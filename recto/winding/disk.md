# Follow one point on a new scroll

[Run the comparison](disk-plan.md#reproduce) · [Plan before testing the last 30 locations](https://github.com/andreaenea0/scroll-layers/blob/60c2d99dfd5c8f9a2b8112596bde67f11e15ac82/recto/winding/disk-plan.md) · [Individual scores](disk-results.csv) · [Data and terms](../../DATA_SOURCES.md)

## Extract a review disk

Use one point on the desired layer in full-resolution XYZ. The program only needs the public level-zero M7 volume. It samples a small cube around the seed. The example uses the standalone PHerc. 125 point from [Vesuvius Seed Surface](https://github.com/guge1930702070-ui/vesuvius-seed-surface/tree/e42b250c4f5fdf6091f4dd5e862580d78e997236). Run from the repository root with Python 3.12 and a C++17 compiler.

```sh
python3 -m pip install -r recto/flow/requirements.txt
python3 -m recto.winding.disk_point demo125 --xyz 5285 4130 10468 --build --fetch cache \
  --surface PHerc0125/representations/predictions/surfaces/20250821151825-surface-20260413222639-surface-m7-L0-th0.2.zarr/0
```

Open `demo125/review.tifxyz` as a separate segment on acquisition `20250821151825`. Our example returned 9,865 vertices and 9,539 complete quadrilaterals. Its XYZ arrays were reread with SHA-256 `6b459dc9791abcdbf98209aede6c84dc5d9ca5323303a43d2eb7e5ccf94b3d00`. We have no accuracy measurement on this point. Use `--offline cache` to require existing cached inputs. Use `--m7 path/to/complete.zarr` for a complete local sparse store, retaining the matching `--surface` key and cache option. Local missing chunks are then treated as zero.

**Inspect gaps and folds.** A 121 × 121 chart is sampled at pitch two on the tangent plane. Physical spacing varies. All three coordinates of unused vertices are −1. The file `support.npz` contains the frame, output mask and diagnostics. A trace code of one indicates a local M7 band before integration. Values 2–10 record one to nine steps of extrapolation. The distance array measures disagreement in voxels between smoothed band tracking and the final height. Of the 9,865 exported vertices in this example, 764 followed an extrapolated step and 1,241 disagreed by over five voxels. These flags can overlap. A disk can interpolate a missing band or choose a neighboring sheet. Check the side of the surface before rendering.

## Test on the other 30 one-point locations

We used the original public Seed Surface manifests, full-resolution M7 cubes, one point, no handles and one common frame at each site. A success requires **all contributing interpolation nodes supported and depth error at most two voxels**. The requested surface is represented by the same published vertices for both methods. This test measures depth in the seed normal direction. It does not measure text quality or 3D error at a steep fold.

| Group | Windows | Seed Surface | Disk | Wins / ties / losses |
|---|---:|---:|---:|---:|
| Further cases on 139, 800 and 1447 | 21 | 54.64% | 58.69% | 12 / 3 / 6 |
| Additional scrolls 814 and 500P2 | 9 | 30.60% | 50.89% | 7 / 1 / 1 |
| **Pre-specified total** | **30** | **47.43%** | **56.35%** | **19 / 4 / 7** |
| Earlier development group | 14 | 64.07% | 77.62% | 9 / 1 / 4 |

Both groups improve on the pre-specified endpoint, which weights windows equally. Subsampling our chart to the peer's four-voxel pitch gives 56.03%. The two masks differ substantially. **Most of the gain comes from allowing additional output.**

| Same 3,259 locations in the 30 additional windows | Seed Surface | Disk |
|---|---:|---:|
| Full interpolation support | 2,173 | 3,191 |
| Supported and within 1 voxel | 996 | 1,158 |
| Supported and within 2 | 1,504 | 1,796 |
| Supported and within 4 | 1,875 | 2,427 |
| Supported with error over 6 | 175 | 494 |
| Within two on the same 2,173 points | 1,504 | 1,492 |
| MAE on the same 2,173 points | 2.199 | 2.180 |
| MAE on each method’s own support | 2.199 | 5.974 |
| Dense MAE ignoring masks | 6.733 | 6.670 |
| Dense predictions within 2 | 1,781 | 1,796 |
| Dense errors over 6 | 551 | 560 |

MAE is mean absolute depth error in native voxels. On the 21 further sites, dense MAE was 8.473 versus 8.395. On the nine additional sites it was 2.523 versus 2.497. Common-support MAE in the latter group got slightly worse, from 2.236 to 2.275. Our dense result improves by only 15 hits within two over all 30 windows.

**Some charts are unsafe to extend.** On PHerc. 1447 locations `20260928183143_80` and `20260928183144_81`, the peer accepts zero and one reference positions. We accept 92 and 140, of which 72 and 95 are wrong by over six. Both dense estimators have mean errors above 45 there. A local height graph cannot express multiple depths at a single projected coordinate. Treat this command as a way to make candidate patches for inspection.

The two-voxel count on common support is 1,209 versus 1,198 for the 21 and 295 versus 294 for the nine. These counts come from `within_shared` in the original comparison JSON. Thus the peer has 12 more close estimates on that subset. For a different geometric reference, see the [104-stroke study](strokes-results.md).

The CSV uses counts per window. Fields prefixed `seed` are the original one-point fused output. `disk4_hits` subsamples our grid by two along each axis. A blank common MAE means the masks have no common positions. Results can overlap spatially within a scroll. The reference meshes and M7 may share upstream data.
