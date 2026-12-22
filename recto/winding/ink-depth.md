# Can Ink Cube tell ink from the blank space beside it?

[Completed run with all reference settings, meshes and offsets](ink-depth-results.md)

This plan fixes one run **before measuring the axis-free method on these queries**. We use [ink-depth-check by loganspitler-oss](https://github.com/loganspitler-oss/ink-depth-check/tree/79e2d7d865706bae8e18ef80bb6cbc4fe40121e4), including its unmodified scoring script. This is a comparison on an existing patch. We have seen labels, previously measured [our radial method](ink-841.md) here and used w00 in development. The seven external results are already public. The three meshes overlap. Treat the results as one case.

## Success criteria

1. **Local ranking.** Beat the strongest of the seven reference settings at four grid steps in the centered nine-plane band. The best published mean is **0.6265792052** for stos-distill with a 128-voxel window. There are 11,286 ink–blank comparisons at this separation (roughly 0.19 mm).
2. **Overall separation.** Beat the best centered band AUC, **0.6730728295** for stos-distill at 256, and exceed both displaced band AUCs for our own field. We require both criteria to call the run a success.

Report point, center (maximum over −4…+4), minus (−13…−5) and plus (+5…+13) on all three meshes, with AUC and local ranking at 4, 8, 16 and 32 grid steps. Use the scorer’s equal-mesh mean and its half credit for ties. Include all offsets, all failures and all reference settings. There is no depth fitting, retuning or checkpoint selection. Nearby pairs share points. A displaced band tests depth sensitivity and cannot identify the next sheet.

## Fixed predictor and query check

Use [axis-free Ink Cube](ink-panels.md) with one frozen [Argus v3](https://huggingface.co/ruiconte/argus-v3/tree/dc8eaad65adda3722a8c57d93fb5cb98811e845b). Each inference receives one native 256³ uint8 crop, with no axis, label, guide or mesh. Query coordinates select the required crops, sheets and output samples. Each score is trilinearly interpolated from the crop's floating-point field. Blend overlapping predictions by the same [tent weights](ink_tiles.py) on the global 192-stride grid. There is no intermediate byte rounding for this benchmark. The reference neural networks, windows and blending differ. This compares pipelines.

We use the six tiles of [Villa PR 2877](https://github.com/ScrollPrize/villa/pull/2877) on PHerc. 841, scan 20250821151531 at 9.366 μm. Before inference, [the adapter](ink_depth.py) checks SHA-256 digests of the ordered indices with labels and every XYZ query against [the reference](https://github.com/loganspitler-oss/ink-depth-check/tree/79e2d7d865706bae8e18ef80bb6cbc4fe40121e4/results/distill.json). It casts the 27 planes to float32 in XYZ order before sampling. The checks passed for all **60,213 positions** (16,041 positives), **1,625,751 queries**, 171 overlapping crops and 1,041 distinct raw blocks. As a control, a constant field of 0.25 passed through the same blending, sample export and external scorer. Every discrimination score was 0.5.

## Reproduce

Follow the [CPU setup](ink-cube.md#quick-check-on-pherc-841) through the environment exports. Start from the repository root with a fresh output directory. Plan on about 2.2 GB for raw blocks alone. The evaluator is a separate NumPy script.

```sh
curl -fsSL https://raw.githubusercontent.com/loganspitler-oss/ink-depth-check/79e2d7d865706bae8e18ef80bb6cbc4fe40121e4/score.py -o depth_score.py
echo '12d8ae45eb1bb75542f7a63bbed76bb9297131e1d45e8dc283a53d1d7ea5bd93  depth_score.py' | sha256sum -c -
python3 -m recto.winding.ink_depth trial-841 --fetch cache --weights cache/argus-v3.pth --prepare
python3 -m recto.winding.ink_depth trial-841 --fetch cache --weights cache/argus-v3.pth
python3 depth_score.py trial-841/profile-{0,1,2}.npz --out trial-841/results.json
```

The last command uses Bash brace expansion. Pass `--limit 8` to the prediction command for at most eight missing crops per run. Rerun in the same folder to resume. Keep software, CPU settings and weights fixed. Use `--offline cache` in place of `--fetch cache` when all inputs are available. Only the aggregate JSON is needed to compare results.

The [float32 option](hunt-demo.md#cpus-without-fast-bfloat16) was added after the protocol was posted, before scoring our method. On hardware without fast bfloat16, run both prediction commands with `--fp32`. The external report records this mode in the checkpoint name. The queries, model, scoring and success criteria are unchanged. Compare one complete precision setting, without switching by segment.

## Credits

[Angelotti et al., *Vesuvius Challenge – CT Scans of Herculaneum Papyri*](https://scrollprize.org/data#how-to-cite), the PHerc. 841 mesh and annotation contributors, DeepakEz for the [benchmark](https://github.com/DeepakEz/villa/blob/50f8c08abb7d54591c480c5f530b42198c31b09a/vesuvius/src/vesuvius/ink_detection/stos/surface_benchmark.py), ruiconte for Argus v3 and loganspitler-oss for the [evaluation and reference results](https://github.com/loganspitler-oss/ink-depth-check/tree/79e2d7d865706bae8e18ef80bb6cbc4fe40121e4/SOURCES.md). Scroll Layers supplies the CT predictor and samples its output at the published probes. Public scan data and derived measurements are [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). New code is MIT. See [data sources](../../DATA_SOURCES.md).
