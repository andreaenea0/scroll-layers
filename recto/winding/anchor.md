# Follow a local sheet from one XYZ point

[Trace a site](anchor.py) · [Block connections](seams.py) · [Separate test results](anchor-results.md) · [Results on the original sites](anchor-original.json) · [Credits and data terms](../../DATA_SOURCES.md)

Click on a sheet in PHerc. 139, record its XYZ coordinates in acquisition **20250728140407** at 9.362 µm, and use that one point to select a surface. The command produces a local TIFXYZ to inspect in VC3D. It can also sample a 17-layer CT stack at the same location. No other marks or nearby meshes are required.

## Try it

Run from the repository root on Linux with Python 3.10+ and a C++17 compiler. The first run may download several GB of public M7 data. Keep the survey folder for later points in the same part of the scroll. The compact survey holds all the pieces at those heights.

```sh
python3 -m pip install -r recto/flow/requirements.txt
python3 -m recto.winding.anchor point --xyz 4187 2743 4471 --survey survey --build --fetch cache --layers
```

Open `point/review.tifxyz` as a separate segment on the same scan. Our test of this example, near a previously labeled location on w041, gave a 288 × 221 grid with **63,010 valid vertices and 62,370 complete cells**. The nearest supported vertex was 1.23 voxels from the seed. We read the XYZ arrays back and verified SHA-256 `f64bda52691ea63eb9672ee032c42965bf60fdead5e09726a90d4e692bab4bb8`. The shape is in grid samples. Pitch is two voxels axially and varies with radius along the other dimension.

* Omit `--layers` to skip raw CT. The [local M7 option](unroll.md#run-it) works here too. Use an uncropped survey from [Sweep](sweep-plan.md#use-it-outside-the-test), or let the command make it. Keep the matched benchmark directory separate.
* With `--layers`, `layers.npy` holds 17 × 384 × 384 native CT intensities as uint8. The viewer grid and the smooth reader sampling positions differ. Use `sampling.npz` for the precise positions and normals and `valid.npy` for the mask. We get **146,560 supported samples** out of 147,456 in the example. The other locations are zero.
* Layer index 0 is +7.5 voxels along the normal. Each successive layer subtracts one voxel. The depth stack can be fed to the [fixed Reader V4 preprocessor](../stack/layer_test.py). No ink model is needed for tracing.
* The command declines an anchor without connected support within four voxels. A different sheet can pass near the seed. Check the original CT, especially where sheets touch. The seed can come from an existing mesh for evaluation or from a human for exploration.

## How it chooses a surface

1. Trace the block containing the point and the block on either side. Each covers 192 axial slices. The [periodic M7 extractor](sweep.py) builds the pieces independently of the point.
2. Compare exposed edges at a shared angle. Require at least 32 supported bridges with a run of 12 consecutive cells. Allow at most one percent steep steps and folds at the join, then screen those defects out of the selected crop. Favor longer, wider joins. All existing angles in a merged block must remain ordered, with a separation of at least six voxels per revolution.
3. At the nearest sampled angle, search six columns and four axial rows to either side. Try matching vertices within four voxels in increasing order of 3D distance. Select the connected set of complete quads incident to the matching vertex. Remove any extra cells implied by the four-corner mask. There is no per-pixel search for another layer.
4. For the reader, resample the triangles at approximately one native voxel spacing. Estimate a local plane using Gaussian weights at σ 8 pixels and the first and second spatial moments of supported neighbors. Move the sample along its normal toward the plane by at most four voxels. Recompute the normal at σ 5 and align it with the original direction. Keep the same support mask. The exported review mesh stays on the M7 trace.

## Development results

We used the [same 30 locations](chart-reader-plan.md) as earlier. Each location supplies one landmark from a known mesh. The labels only score the output. These are familiar sites on a public training corpus. The fixed reader may have seen the labels.

On the [multi-turn chart](extended.md), smooth sampling raised mean average precision (AP) from **60.91% to 73.00%** on the 15 accepted sites. Changing just the normals gave 60.34%. Smoothing after the [more local CT adjustment](drift.md) gave 72.74%. We therefore test the smooth M7 sampler on its own.

On the three-block estimator above, geometric selection succeeds at **27 of 30** sites. Cases 13, 21 and 24 are declined. Both samplers have 1,739,781 supported matches among 2,148,844 supervised pixels, including 938,465 marked ink. Unsupported positions rank below all predictions.

| Group | Windows | Original AP | Smooth AP | Wins / ties / losses |
|---|---:|---:|---:|---:|
| All accepted | 27 | 64.95% | 76.94% | 24 / 1 / 2 |
| Also covered by the large chart | 15 | 62.39% | 72.77% | 12 / 1 / 2 |
| Additional sites | 12 | 68.15% | 82.14% | 12 / 0 / 0 |

Mean AUROC is 65.21% before and 75.50% after. AP declines at sites 6 and 19. Site 29 ties at 33.36% with AUROC 13.50%, a severe failure with incomplete coverage. The [two-flank estimator](../stack/layer-results.md) uses more input geometry and also accepts 27, with a different set of omissions. Its original 79.42% mean AP on that set remains higher. No score here establishes new writing or continuous readable area.

The [separate 31-window test](anchor-results.md) keeps the survey method, local orientation and smoothing rules fixed. It gains 8.62 AP points on 28 accepted windows.
