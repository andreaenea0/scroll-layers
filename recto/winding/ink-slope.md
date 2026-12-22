# Follow the CT between Ink Tie marks

[Results on three scrolls](ink-slope-results.md) · [Measurements](ink-slope-results.json)

[Ink Tie](ink-tie.md) fits a layer through scattered XYZ marks. A single depth field for the whole volume can drift between marks, especially where neighboring sheets diverge. The optional `--slope` pass estimates the normals **on the moving sheet** and integrates their slopes while keeping every original mark fixed.

Use the [same inputs and environment](ink-tie.md#local-use). To inspect both fits, use separate output folders.

```sh
python3 -m recto.winding.ink_tie scan.zarr before --csv marks.csv
python3 -m recto.winding.ink_tie scan.zarr after --csv marks.csv --slope
```

Look at `normal_refinement` in the second `sheet.json`. The two shift statistics are the 95th percentile and maximum absolute movement in native voxels among retained vertices. Inspect any large movement against the original CT. In development the shift reached **35 voxels** in one fit. That is enough to switch sheets. A single connected mesh and accurate marks do not guarantee the surface followed the intended face between them. The original solver remains the default.

### Algorithm

1. Average gradient outer products over all voxels of each 4³ cell. Blend overlapping tiles before smoothing. Estimate the dominant direction of intensity change on an eight-voxel lattice.
2. Place a four-voxel grid on the original solution. For each edge, find the height change consistent with the direction sampled at its two ends. Solve for a smooth correction to the original slope field. The linear operator combines the grid Laplacian and its square, diagonalized by cosine transforms.
3. Remove the correction at the marks by solving a small interpolation problem with a broad Gaussian, a localized response to a point constraint and a constant. Repeat five times on the moving grid. On nearly flat patches use broader spatial smoothing and attenuate the update. The only parameter controlling this adaptation is the initial root mean square slope, with extreme slopes clipped.
4. Return to the original two-voxel grid. Enforce all marks on native triangles, drop unsupported or discontinuous quadrilaterals, and verify that the marks remain in a single connected component.

[Implementation](ink_slope.py) · [VC3D input and export](ink_tie.py) · [Scoring](ink_tie_testbed.py). This solver uses only CT and the same points as Ink Tie. The optional ink reader runs after fitting.

## Comparison

**Development** used the 9B and 500P2 panels. We inspected surface distances at 3, 6 and 12 marks and adjusted smoothing and correction strength. With six marks the approximate fraction of all reference positions within four voxels rose from 39.8% to 75.6% on 500P2 and from 86.5% to 89.2% on 9B. With three marks on 9B it fell from 66.0% to 62.2%. Retain the three-mark loss.

**Transfer** uses the previously studied 841 panel, with no development of this correction on it. Freeze the method before testing 841 or reader outputs on any of these corrected grids. Use the [same fixed evaluation](ink-tie.md#three-panel-test) and the original integrated layer solution as the stronger control. With six marks require higher equal-panel mean adjusted AP **and** higher mean largest contiguous reference area within four voxels. Report separately whether both improve on 841. Report all panels at all three mark counts and keep failed fits with zero credit. Mark locations are simulated from the known reference. The reference also informs the common tile footprint.

After [preparing the inputs and running the original comparison](ink-tie.md#three-panel-test), use

```sh
python3 -m recto.winding.ink_tie_testbed first/crops-ridges span-trial slope-trial \
    --offline cache --v4 cache/reader-v4.pth --slope
```

The per-panel file is `slope-results.json`. Use a fresh output directory with each new method. The slope pass requires another read of each raw tile and memory for a six-channel float32 field on a grid with pitch four. Use a smaller box if the projected region folds over itself.

[CT, reference labels and reader credits](ink-tie.md#three-panel-test) · [Data terms](../../DATA_SOURCES.md). Original software MIT, derived data and measurements CC BY-NC 4.0.
