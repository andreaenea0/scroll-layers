# Give both raw-crop pipelines the same Reader V4

[Ink Cube](ink-panels-results.md) used Argus v3, while [HTC682's Ink in 3D](https://github.com/HTC682/ink-in-3d/blob/e6c80d47f83d19d056ad8aad7da31a146c3afa03/SOURCES.md#models-and-code) used Domenico Russo’s Reader V4. The earlier advantage on 500P2 and 841 could come from the reader, and we lost on 9B. Here we replace our checkpoint with the same [Reader V4](https://huggingface.co/domenicor046/reader-v4/tree/56c942feb458384fc0c7848934f67f3c6d393aaf) used by HTC682, SHA-256 `d3bf96b910916d0a9653aaaf11d6033cbc17b3db32c0130a56084917fab8fecb`.

[Results on all panels](ink-panels-v4-results.md) · [Nearby pairs](ink-panel-pairs.md)

## Fixed comparison

We know earlier [panel scores](ink-panels-results.md) and have used Reader V4 to reread selected editable surfaces in [Ink First](ink-first.md) and [Ink Span](ink-span.md). This protocol fixes the full raw-cube comparison before measuring its Reader V4 scores.

- Each pipeline estimates its own geometry from a 256³ uint8 crop, runs its frozen reader in both directions and projects scores back into the volume. There is no model training here. Hold Ink Cube's geometry, 4-voxel pitch, normalization, default bfloat16 inference, averaging, integer tiling and byte quantization fixed. The same checkpoint does not make the two pipelines identical. The implementations, precision, image preparation, depth sampling and blending can all affect performance.
- Use every one of the [526,496 known cells](ink-panels.md#three-panel-test-fixed-before-measuring-ink-cube) and the original evaluation script's sampling and tie rules. Include all 77 Ink Cube crops across the three panels. Compare against both supplied HTC682 predictions. Require greater equal-panel mean **surface average precision** and greater mean **fraction of positives higher at the center than the average of both ±12 probes** than each HTC682 variant. Require improvements over Contrast on at least two panels for both measures.
- Also report the loss or gain compared with the earlier Argus run, including PHerc. 9B. The side probes have no separate truth. This is a fixed comparison on reused panels with possible model-assisted labels. It does not evaluate readable words or establish a leaderboard ranking.

## Run

Follow the [Ink Cube setup](ink-panels.md). For a single local crop add `--reader-v4` to the cube command and give a different weights path. For example

```sh
python3 -m recto.winding.ink_cube cube.npy ink.npy --axis-free --reader-v4 \
    --weights cache/reader-v4.pth --fetch-weights
```

[Repeat the comparison](ink_panels_v4.py) with

```sh
python3 -m recto.winding.ink_panels_v4 cache matched-v4 \
    --weights cache/reader-v4.pth --fetch
```

The runner uses [Ink Cube](ink_cube.py), the [V4 loader](ink_reader_v4.py) and the existing [panel evaluator](ink_panels.py). Use a new folder for any change of data or code. Add `--limit 4` to compute up to four new crops per call, or `--only PHerc0009B` to select one panel. Pass `--fp32` for CPUs without fast bfloat16. The output folder separates precision settings. Keep the NPY, intermediate crops and reports together.

[Data and attribution](../../DATA_SOURCES.md) · [HTC682 sources](https://github.com/HTC682/ink-in-3d/blob/e6c80d47f83d19d056ad8aad7da31a146c3afa03/SOURCES.md) · [CT credit](https://scrollprize.org/data#how-to-cite). Code is MIT. Derived data and measurements are CC BY-NC 4.0.
