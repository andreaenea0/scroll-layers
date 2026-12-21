# Which repaired regions still warrant inspection?

[Papyrus Repair](https://github.com/salasana7/papyrus-repair/tree/bae01dea0e894d54e7e5ff9cf4f21455c4dad67d) supplies an unusually useful comparison. It has Reader V3 logits from the same 24 artificial gaps with harmonic interpolation, VC3D inpainting, a repair guided by M7 and the intact public surface. We can test a change in **how to prioritize areas** with exactly the same Reader outputs for every comparison.

[All eight comparisons](ink-context-results.md) · [Code](ink_context.mjs) · [Evaluation](ink_context_test.mjs)

A short response may be isolated noise, part of a coherent stroke, or the edge of a weak patch of ink. We replace the score used for triage with an average over a wider neighborhood. Apply a separable box mean of radius 27 pixels in both axes three times, reflecting at the edges. This has a one-dimensional standard deviation of about 27.5 pixels, or 0.238 mm here. The field extends across the gap boundary into intact material. The width is fixed in pixels for this experiment. **Retain the original high-resolution scores for reading.** Spatial averaging can join strokes, make shapes disappear and relocate peaks. It cannot provide transcription evidence or repair geometry.

## Development on w058

We knew the author's published baselines on both windings. We used the first 12 gaps for development, looking at combinations of the different repairs, Gaussian widths, wider spatial pools, clipping and contrast changes. Wider averaging worked even on one input. We chose the simple three-pass radius-27 filter for the primary test. A clipped version is secondary and includes a short preliminary smoothing pass, a bound of [-1, 0.6] and the same regional mean. The filter never uses labels or the location of the holes. The operating point and evaluation do use the reference labels.

On w058, the M7-guided repair recovered 89,430 of 199,015 ink pixels at the original 5% background budget. Wider averaging on the same input found 99,731. Average precision increased from 0.70707 to 0.71744. We reproduced the author's hit and false-positive counts exactly for all four original maps. This is a development result.

## Transfer decision fixed on the remaining winding

At plan time we have neither downloaded the w060 arrays nor scored any of our variants there. We know the original aggregate results and have studied w060 elsewhere. This is an evaluation on one more winding of the same scroll.

1. Read each pinned 1152 × 1536 logit array with no registration or orientation changes. Compute all three versions per input before loading the labels.
2. Use the center 256 × 256 pixels of each 384 × 384 tile and intersect with the certainty mask as in the [original protocol](https://github.com/salasana7/papyrus-repair/blob/bae01dea0e894d54e7e5ff9cf4f21455c4dad67d/data/protocol.md). The published ink and certainty arrays are already binary. Keep every tile. A gap without both classes has no individual score but contributes any labeled pixels to the winding.
3. Group ties. Measure average precision and recall on the largest set of predictions admitting at most 5% of labeled background pixels. Thresholds are chosen independently for each score map on each winding. At individual gaps, threshold locally for diagnostics. These are matched budgets, not fixed thresholds for deployment.
4. **Primary.** For the M7-guided repair on w060, require higher ink recall at 5% and higher average precision with the wider field than with the original Gaussian at sigma four. Include the same change on harmonic, VC3D and intact inputs and the clipped diagnostic on both windings regardless of outcome. Compare counts only after checking the original controls.
5. The 24 gaps are spatially clustered. A win at the winding level can still lose on individual gaps. This does not measure small strokes, visual sharpness, surface continuity or time saved.

## Reproduce

Use Node 22 or later. Set `examples` to the [Papyrus Repair examples](https://github.com/salasana7/papyrus-repair/tree/bae01dea0e894d54e7e5ff9cf4f21455c4dad67d/examples) at that revision. Only the five NPZ files per winding are needed.

```sh
node recto/winding/ink_context_test.mjs --test
node recto/winding/ink_context_test.mjs "$examples" w058
node recto/winding/ink_context_test.mjs "$examples" w060
node recto/winding/ink_context_test.mjs --map "$examples/w060/guided.npz" region.tif
```

The optional output is a float32 TIFF in logit units. Open beside the original. For arrays of other sizes use `region(logits, width, height)` from the module with a row-major Float32Array. Keep the physical sampling in mind.

Original software is MIT. Credit Angelotti et al. and the Vesuvius Challenge for PHerc. 1447, Youssef Nader and collaborators for [the reference surfaces and labels](https://huggingface.co/datasets/YoussefMoNader/ink-8um-pherc1447-surfaces), Domenico Russo for [Reader V3](https://github.com/DomRusso2/reader-v3), and salasana7 for the [public repair trial, methods and predictions](https://github.com/salasana7/papyrus-repair/tree/bae01dea0e894d54e7e5ff9cf4f21455c4dad67d). Derived data and measurements are [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). Changes include filtering and recomputing rank statistics.
