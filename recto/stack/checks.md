# Is there another sheet on either side of w060?

[Three-sheet results](results.md) · [Run the separate one-sheet fits](README.md) · [Material counts and phase checks](diagnostics.json)

This is a different experiment on PHerc. 1447. We **supply w060** and ask for a single surface between each pair of numbered meshes, 58–60 and 60–62. The checks are exploratory. We have no numbered target at either intermediate position. Existing segments may cover some of the same material.

The two candidate surfaces have areas of 20.98 and 21.77 cm². Those numbers describe the size of the predictions. The single-sheet test found at least one separate M7 peak on 83.01% and 75.78% of active profiles, respectively. CT and a second model support part of each surface. A third check favors equal spacing.

A later [comparison with public ATLAS meshes](atlas.md) found 6,820 eligible positions using the flanks alone. The fitted method trails local peaks on 58–60 and edges ahead on 60–62. Coverage is limited to about one in twenty input positions.

## Intersections with material

For each common ray we count a hit when a mesh intersection lies within three native voxels of an interior peak. We test the raw scan and the cosine channel of the [Lasagna prediction](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc1447/representations/predictions/lasagna/20250521151220-lasagna-20260419180421/PHerc1447.lasagna.json) separately. “Both” requires two hits on the same ray. They may occur at different positions within the tolerance.

| Method | CT 58–60 | Lasagna 58–60 | Both 58–60 | CT 60–62 | Lasagna 60–62 | Both 60–62 |
|---|---:|---:|---:|---:|---:|---:|
| Midpoint | 13,235 | 29,801 | 7,084 | 12,296 | 23,409 | 5,783 |
| Local M7 | 15,310 | 46,489 | 12,474 | 14,697 | 43,964 | 11,544 |
| VC3D out | 10,357 | 29,714 | 6,405 | 10,384 | 26,204 | 5,753 |
| VC3D in | 13,395 | 31,058 | 7,579 | 12,759 | 27,773 | 6,963 |
| Review | 15,807 | 46,673 | 12,900 | 15,056 | 44,332 | 11,994 |
| Supported | 14,195 | 43,168 | 12,332 | 13,096 | 38,412 | 11,225 |

Of 69,548 and 73,057 rays, 69,545 and 73,056 had valid samples in the two fields. All methods use those denominators. Missing triangles count as misses. The review mesh gains **426** and **450** joint hits over local M7. Its stricter subset removes many crossings.

At three-voxel tolerance, 2,172 and 1,781 review quads had all four vertices supported by both fields. They cover 0.6454 and 0.5224 cm². The largest edge-connected components cover just 0.0163 and 0.0133 cm². These results do not establish continuous coverage through a whole turn.

- Sample along the same rays at one native voxel spacing. Smooth with a Gaussian of standard deviation 0.8 voxels. Require an interior maximum at least four voxels from both boundaries. Toward each boundary require a low sample strictly inside the gap.
- For CT use a peak of at least 90 and a low sample below 60. For the cosine field use ≥0.2 and <0 after mapping 0–255 to −1 to 1. Sample Lasagna level 1 at half the native XYZ coordinates. The [code](material.py) fixes the interpolation, thresholds and validity mask.
- Raw CT and model outputs derived from the same scan are correlated. Neither guarantees correct sheet identity. The comparison can reward a method that crosses more rays.

## What the public winding model says

We ran the Vesuvius [9 µm winding model](https://huggingface.co/scrollprize/winding_model_9um/tree/6e153b0eb51d1637185949750adffe7fa3f4f13e) on 40 regularly spaced neighborhoods of w060. The score asks whether the model sees about one turn on **each** side of the proposed surface. A column matches when the candidate falls inside the two boundaries and both estimated phase differences are in [0.5, 1.5). We count missing candidates as misses.

| Method | 58–60, all | 60–62, all | 58–60, two turns | 60–62, two turns |
|---|---:|---:|---:|---:|
| Midpoint | 78.43% | 82.59% | 96.23% | 95.81% |
| Local M7 | 64.55% | 66.44% | 88.39% | 83.62% |
| VC3D out | 58.07% | 58.40% | 83.51% | 78.14% |
| VC3D in | 55.92% | 52.18% | 77.29% | 69.57% |
| Review | 65.39% | 65.24% | 90.17% | 82.00% |
| Supported | 47.28% | 48.98% | 69.06% | 66.70% |

The denominators are 329,877 and 321,190 valid columns. The last two columns restrict to 203,242 and 212,603 with a total predicted phase change in [1.5, 2.5). **The midpoint wins this test.** That criterion rewards almost equal phase intervals, which need not put a point on material.

We also ran two additional sites separately, using coordinates highlighted by [Ghostkit](https://github.com/EconLearn/ghostkit). In the close neighborhood at w060 row 152, column 228, median phase changes were 1.525 and 1.410 turns. The supported proposal yielded 89 and zero interior crossings among 4,554 and 5,878 valid columns. At row 114, column 150 the medians were 1.644 and 1.981. Almost every review crossing there passed the phase check. These sites are excluded from the table.

The [phase script](phase.py) samples 128 × 128 × 384 CT slabs at 9.6 µm along each local normal. It scores the central 96 × 96 columns, requires nonzero central CT and accepts gaps strictly between 4 and 80 native voxels. The regular sites span the valid w060 grid extent in five rows and eight columns. Nearest valid vertices locate the centers. Nearby columns are correlated. The output is a model diagnostic, with no external ground truth for phase.

## Repeat the checks

First generate `inner` and `outer` as in the [instructions](README.md). Use the same `native` directory as the three-layer test. It should contain the one-step VC3D results from 58 and 62. Add one step in each direction from 60 and compile the triangle intersection helper.

```bash
python3 -m pip install requests
c++ -O3 -std=c++17 -fPIC -shared recto/winding/crossing.cpp -o recto/winding/crossing.so
for side in in out
do
  python3 -m recto.stack.vc 1447 60 "$side" 1 native --apprun /path/to/AppRun --m7 /path/to/surface.zarr --fetch cache
done
python3 -m recto.stack.material inner outer native material --fetch cache
```

For the optional phase check, install the CPU version of PyTorch (tested with 2.10.0). Download the [upstream Python module](https://raw.githubusercontent.com/ScrollPrize/villa/5a4388f08cc547e6a1a037f949173e731a3e7aa2/vesuvius/src/vesuvius/neural_tracing/winding_models/winding_model.py) and [weights](https://huggingface.co/scrollprize/winding_model_9um/resolve/6e153b0eb51d1637185949750adffe7fa3f4f13e/ckpt_final.pth). Inspect the source before use. The script checks both SHA-256 digests before loading the pinned upstream code and weights. Neither is included here.

```bash
python3 -m recto.stack.phase inner outer native phases --fetch cache --source winding_model.py --checkpoint ckpt_final.pth
```

In [diagnostics.json](diagnostics.json), material arrays begin with crossing, CT, Lasagna and joint counts. Additional entries for the two review variants give complete faces, area in cm², component count and largest component in cm² for each test. Phase arrays count interior intersections, matches, matches on two-turn columns and intersections on one-turn columns, then sum the mean absolute deviation of the two increments from one turn. Buckets are split at 0.5, 1.5 and 2.5 turns.

[Source credits and data licensing](../../DATA_SOURCES.md)
