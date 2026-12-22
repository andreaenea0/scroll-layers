# Does the advantage on PHerc. 841 survive changing readers?

Ink Cube can now use Domenico Russo’s original **Reader V3**. Argus v3 starts from this model. The [stronger cross-project comparison](ink-depth-results.md#a-stronger-comparison-with-another-raw-ct-predictor) uses different readers. This follow-up holds that part closer to the competitor and tests the effect of replacing our own reader. It fixes one default run before collecting any Reader V3 scores here.

[Full matched-checkpoint results](ink-depth-v3-results.md)

## Test

Use the identical coordinates, CT blocks, axis-free field, depth sampling, score blending, intensity preprocessing, precision setting and external evaluation as in the [Argus run](ink-depth.md). Change the checkpoint alone to the [original Reader V3](https://huggingface.co/domenicor046/reader-v3/tree/aee1d64bced4eb35546348f3d276b9e2a0b99c46), whose SHA-256 digest matches [the one documented by ViewsEngineer](https://github.com/yuichi916/vesuvius-ink3d/blob/770107e72c785aa202f92a31e0ed4d9a7c7f85fc/README.md).

- **Question 1.** With original Reader V3, is mean centered maximum ±4 AUC greater than the **0.8257** reported by the submitted 256³ ink3d default? Also compare the earlier 224³ Reader V3 run at 0.8285. This remains a cross-report comparison. The input geometry, reading directions, implementation of the crop, normalization, interpolation, quantization and tiling can differ. The external CSV does not supply coordinate hashes.
- **Question 2.** How much do centered AUC and four-step pair ranking change when switching from Argus to Reader V3 inside Ink Cube? Report the same three meshes, all four bands, pair distances, depth offsets and five extra aggregations as before. Keep both runs. No ensemble or model selection.
- The Reader V3 weights and code are publicly released. Their author and the upstream training data contributors retain credit. We use a frozen model and perform no training. The evaluation uses [the published supervision and validation masks](ink-depth-results.md#what-was-measured) on previously seen data.

## Reproduce

Follow the [same setup and scorer download](ink-depth.md#reproduce). Use a new folder for the experiment. Reader V3 results use a separate subdirectory. Add `--limit 8` to the prediction command to resume in batches.

```sh
python3 -m recto.winding.ink_depth trial-841 --fetch cache \
    --reader-v3 --weights cache/reader-v3.pth
python3 depth_score.py trial-841/reader-v3/profile-{0,1,2}.npz \
    --out trial-841/reader-v3/results.json
python3 -m recto.winding.ink_depth_extra trial-841/reader-v3
```

For direct prediction on your own native 256³ uint8 ZYX array, use

```sh
python3 -m recto.winding.ink_cube cube.npy ink.npy --axis-free \
    --reader-v3 --weights cache/reader-v3.pth --fetch-weights
```

[Checkpoint verification](ink_reader_v3.py) · [Reader V3 repository](https://github.com/DomRusso2/reader-v3) · [Scan attribution, data terms and reference methods](ink-depth.md#credits). The new code is MIT. Derived measurements use CC BY-NC 4.0.
