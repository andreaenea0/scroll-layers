# Which surface should open first?

[Ink Hunt](ink-hunt.md) turns raw CT into editable TIFXYZ surfaces. With a single surface the original method reached [4,834 of 21,139](ink-hunt-results.md#is-one-proposal-enough) annotated ink locations in a previous test. With three attempts it reached 9,631. In 18 of 55 crops the first choice missed the target entirely and another candidate reached it. These are counts of geometric proximity. We want to know if a reader actually recovers ink from the first surface.

[Results on all 36 crops](ink-first-results.md) · [Connect adjacent crops](ink-span.md)

## Reread a real surface

Use the [Ink Hunt setup](ink-hunt.md#local-use). Supply a native 256³ uint8 CT block or a larger local scan. For the latter, specify the position with `--origin-zyx Z Y X`. A 256³ input uses this option for its original scan coordinates. For the matching VC3D volume, also supply `--volume-id ID`.

```sh
python3 -m recto.winding.ink_hunt block.npy candidates \
  --weights cache/argus-v3.pth --reread-v4 cache/reader-v4.pth \
  --fetch-weights --first agreement
```

Everything after the two model downloads runs locally. The first call checks both checkpoints. To keep the original first choice and still see all three maps, leave out `--first agreement`. Add `--review 9.366` for the [VC3D workflow](ink-store.md), replacing 9.366 with the input pitch in micrometers. Check each trace against the raw CT. A competing sheet can carry ink too.

For each `rank-NN.tifxyz`, inspect `readings/rank-NN.tif` (float32 probability) together with `readings/rank-NN-valid.tif` (255 for support). Invalid cells have a zero placeholder and are excluded from scoring. A vertex at row r and column c lies at pixel (2r, 2c) in the maps. The maps preserve the surface chart including any distortion. They have no inferred text, dewarping or contrast stretching. `readings/readings.json` records each original vote rank and the two second-pass support scores.

The [renderer](ink_reread.py) reads triangles on the same float32 lattice written to TIFXYZ. It requires a full cell and valid neighboring coordinates for the normal. It samples 18 raw CT planes, takes the two 17-plane views in opposite directions and averages the aligned Reader V4 responses. The weight at p in crop coordinates is exp(−‖p − 127.5‖² / (2 × 76²)). **Agreement** sums Reader V4 × Ink Cube × weight on the surface, **reader_support** sums Reader V4² × weight. Larger regions with strong responses can outrank small ones. Neither score estimates the probability of choosing the intended face.

[Ridges](ink-ridges.md) is a separate one-surface selector using only spatial agreement among Argus responses. The optional evaluator flag adds it alongside the six methods below.

## Three-scroll test fixed before first-surface scoring

We previously scored [Ink Cube at the known positions](ink-panels-results.md) on the same public [HTC682 panels](https://github.com/HTC682/ink-in-3d/tree/e6c80d47f83d19d056ad8aad7da31a146c3afa03). We know those results, the earlier Ink Hunt scores on other contexts and the coverage counts below. We have not compared first-surface Reader V4 maps on these panels. We are testing one way to select the first editable surface. There is no training or selection using the outcome.

Use a 256³ crop on the global grid every 192 voxels. Assign each **known** point to the crop interior where the largest absolute coordinate difference from 127.5 is below 96. Require at least 1,024 known cells per interior, regardless of ink count. This uses the reference to locate regions for testing. A predictor receives only the raw CT inside that crop. Keep every eligible interior, including any with zero hits. The full CT crops overlap. The evaluated cells on each panel do not.

| Panel | Crops | Included labelled cells | Available |
|---|---:|---:|---:|
| PHerc. 9B | 5 | 56,985 | 57,504 |
| PHerc. 500P2 | 19 | 294,062 | 294,912 |
| PHerc. 841 | 12 | 171,434 | 174,080 |
| Total | 36 | 522,481 | 526,496 |

**One surface per crop.** Center, Peak, Weighted and Vote keep their original first choice from [the prior comparison](ink-hunt.md#fixed-transfer-test). Reader support and Agreement choose from the same three vote proposals. Use unmodified Reader V4 on the chosen surface for every method. Reranking requires reading up to three surfaces. Dimension, pitch, CT context and the one-surface review budget stay fixed. Report these as complete pipeline choices. Ranking by Reader V4 uses that same reader twice. Labels include pseudo-labels and training overlap is possible.

**Primary measure.** Intersect the reference location with the grid along the common chart depth direction and require distance ≤4 native voxels and complete support for bilinear sampling of Reader V4. For each panel, pool reached scores and compute average precision with ties grouped. Multiply by the fraction of all labelled ink reached. Thus missed ink earns zero. An empty result scores zero. Unreached blank cells are outside the ranking. Always give ink and blank coverage separately. No assumption is made about ink on a different sheet.

Average the three panel scores equally. Require **Agreement** to beat every original first choice including Vote and improve on Vote on at least two panels. Separately, report whether **Vote** beats all three earlier controls. Include the Reader support control, sensitivity at two and eight voxels, and per-crop selection. There is no best-of-three scoring or pooling over unchosen grids.

## Reproduce

```sh
python3 -m recto.winding.ink_first first --fetch cache \
  --weights cache/argus-v3.pth --v4 cache/reader-v4.pth
```

Use a new output directory. Add `--limit 3` for three missing crops and repeat to resume. Keep code, CPU settings and weights fixed. Use `--offline cache` after populating the cache. Local crop files contain the sampled probabilities and distances. Only summary counts and measurements need to be shared.

The optional [float32 mode](hunt-demo.md#cpus-without-fast-bfloat16) was added after fixing this comparison, before testing the real panels. It changes the precision used by Argus v3 on CPUs without fast bfloat16. Use `--fp32` consistently for both the standalone command and benchmark on such machines. Keep Reader V4 and all first-surface methods at the same settings across the three panels.

## Credits

[Angelotti et al., *Vesuvius Challenge – CT Scans of Herculaneum Papyri*](https://scrollprize.org/data#how-to-cite), the label contributors and [HTC682](https://github.com/HTC682/ink-in-3d/blob/e6c80d47f83d19d056ad8aad7da31a146c3afa03/SOURCES.md) for registered evaluation panels. We generate candidate surfaces from the scans, resample their intensities and compare the predictions to the supplied labels. Scans, panel data and derived measurements are [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). [Argus v3 by ruiconte](https://huggingface.co/ruiconte/argus-v3), [Reader V4 by Domenico Russo](https://huggingface.co/domenicor046/reader-v4/tree/56c942feb458384fc0c7848934f67f3c6d393aaf) and [Villa](https://github.com/ScrollPrize/villa) supply the model weights and inference components. See [data sources](../../DATA_SOURCES.md). New code is MIT.
