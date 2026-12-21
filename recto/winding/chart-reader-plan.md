# One landmark per labeled region on a multi-turn chart

[Scorer](chart_reader.py) · [Unrolling](unroll.md) · [Case list](../stack/layer_test.py) · [Model and data](../stack/layer-plan.md#run)

**Question.** Does a segment grown with M7 alone retain enough of the expected face for a fixed ink reader to rank known ink better than it does on displaced layers?

We fixed this test after growing and inspecting the chart and checking landmark support, and before scoring Reader V4 on this chart. We already know other results on these public labels, including the [separate two-flank experiment](../stack/layer-results.md). There is no claim of independent training data, previously unseen labels or new writing.

## Inputs and selection

1. Use PHerc. 139 in volume `20250728140407`. Run the full growth limit of 64 additional slabs per side. The [growth rule](unroll.py) stops early on loss of overlap or at the volume boundary. Use the largest screened component with no manual contact edits. Its packed radius field has SHA-256 `dd4b14df3dbc923524ccca05d85a8539e7774a64ef53646c63f8396b934e1b10`.
2. Take all 30 earlier windows. A single XYZ landmark at the center of the annotated window selects one visit of the chart. At the nearest sampled angle, search ±6 columns and ±4 axial rows at each visit. Choose the closest valid vertex in 3D. Decline the entire case if no point lies within four native voxels. This uses reference geometry to find the test location. The reference mesh does not enter growth, change the surface or select individual turns by pixel.
3. Geometry accepts cases **6, 7, 8, 9, 11, 12, 14, 15, 17, 19, 20, 22, 23, 26, 29**. Report the other 15 as abstentions. Use no replacements. All 15 accepted regions count equally, including regions with holes.
4. Sample the actual triangles on a 384 × 384 grid, one native voxel per axial step and one voxel of arc length at the landmark radius per angular step. Require all four vertices of the containing quad and a valid smoothed normal. Use 17 raw CT layers at offsets −8.5 through +7.5 in descending order along that normal. Compare the same mask and orientation with the depth stack shifted by −12 and +12 voxels. These shifts can hit other sheets. They are displacement controls, with no verified sheet identity.
5. Predict with the [existing fixed reader and normalization](../stack/layer_test.py). For scoring, map supervised pixel centers from the central 320 × 320 label region to the nearest output pixel using axial position and signed angle scaled by the landmark radius. Include repeated matches. Rank missing support and out-of-frame positions below all predicted scores. If an entire score field is missing, a constant score gives prevalence AP. Report support, prevalence, average precision (AP) and AUROC. Save numerical summaries only.

## Decision rule

Average AP across the 15 accepted regions with one vote per region. Require both a higher mean and wins on at least 8 of 15 regions **against each displaced control**. Report losses even if the aggregate test succeeds. Comparisons with earlier reconstructions are descriptive because the grids and score registration differ. This is a signal check at known locations. It does not measure continuous readable area or the ability to discover a location without an anchor.

## Run

Follow the [Reader V4 setup](../stack/layer-plan.md#run) and [M7 cache instructions](unroll.md). The full run can use many GB of downloads. From the repository root run

```sh
python3 -m recto.winding.unroll extended --build --fetch cache --slabs 64
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 -m recto.winding.chart_reader extended/chart.npz chart-scores \
  --weights reader-v4.pth --labels datasets --mesh public-bucket --fetch cache
```

[Credits and data terms](../../DATA_SOURCES.md)
