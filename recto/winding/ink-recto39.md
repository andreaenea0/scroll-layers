# Which raw-cube reader follows the annotated layer?

[Results for all 39 cubes](ink-recto39-results.md) · [Score file](ink-recto39-results.json)

A CPU repeat of [Zeel Patel’s Recto test](https://github.com/Kapersky1337/recto-3d/blob/d81c5bb4185cc5905f910b48c5b86879d31b919a/benchmark/PROTOCOL.md) with **Ink Cube** as the detector. This protocol was written after seeing the published Recto results and before producing Ink Cube scores on this test. Some source scrolls and related labels have appeared in earlier work in this repository. No claim of unseen scrolls.

Both systems use Domenico Russo’s [original Reader V3](https://huggingface.co/domenicor046/reader-v3/tree/aee1d64bced4eb35546348f3d276b9e2a0b99c46) with SHA-256 `ea405417450abd8ace1b8ff79ebce3adb646c5e48ab95da46844d77efe984d8a`. Recto combines M7 and local curved patches. Ink Cube integrates a coordinate field from CT texture, then reads a stack of curved sheets from both sides. Use the existing [axis-free Reader V3 version](ink-depth-v3.md) on CPU with bfloat16 reader inference. No axis, location, registration, annotation, mesh or neighbor enters the detector. No M7 or other trained component beyond Reader V3 in Ink Cube. Compare against [Recto’s published CSV](https://github.com/Kapersky1337/recto-3d/blob/d81c5bb4185cc5905f910b48c5b86879d31b919a/results.csv). The implementations and precision differ.

## Decision before running

Use all 39 test cubes in Patel’s order. The primary metric is mean AUROC over the 37 mixed cubes with equal weight per cube. Count a win over Recto only if the mean exceeds **0.8390350261** and Ink Cube scores strictly higher in at least **19** mixed cubes. Report B1 (PHerc. 846B), C0 (306B) and H0 (500P2) separately, including both all-background B1 cubes for false positive measurements. B0 is unused.

1. With only one 256³ uint8 crop, generate and round **every voxel** to the nearest byte first. Then call Patel's unmodified `measure` on the volume divided by 255. Keep native CT hash, pixel identity hash check, interior counts, score-volume hash and runtime. No selecting queries to save inference.
2. Within each cube, compare the maximum of nine trilinear samples (−4 through +4) on the provided normal at points whose coordinates lie in [32, 223]. Also report all-points maximum, center, nine-sample mean, both displaced maxima at ±13, and the number of mixed cubes beating both displacement controls (Recto 31/37). The displaced slabs may include real ink.
3. Include all 27,918 of Patel’s local pairs across 32 cubes, using his pairing and tie rule. Report unweighted mean by evaluable cube. Report the two reversals on H0 and show a sensitivity analysis excluding the two cubes [closest to Reader V3 training meshes](https://github.com/Kapersky1337/recto-3d/blob/d81c5bb4185cc5905f910b48c5b86879d31b919a/benchmark/EXPOSURE.md). These diagnostics do not replace the primary result.

The same strokes contribute many pixels, and several crops share a surface. This measures discrimination at those annotations. Correct registration, stroke identity and correct sheet assignment are separate questions. Preserve the published coordinates and normal signs, including in anomalous cases. Do not repair or reselect examples after scoring.

## Reproduce

Follow the [CPU setup](ink-cube.md#quick-check-on-pherc-841) through the environment exports. Add `requests`, `Pillow` and `dynamic-network-architectures==0.4.4` for the upstream imports. Use a fresh output directory and a trusted copy of the exact Recto revision. From this repository's root run

```sh
git clone https://github.com/Kapersky1337/recto-3d.git ../recto-3d
git -C ../recto-3d checkout --detach d81c5bb4185cc5905f910b48c5b86879d31b919a
python3 ../recto-3d/benchmark/rebuild.py --group B1 C0 H0 \
    --cache ../recto-3d/reference --out ../recto-3d/benchmark
python3 -m recto.winding.ink_recto39 ../recto-3d trial39 \
    --weights cache/reader-v3.pth --fetch-weights
python3 -m recto.winding.ink_recto39 ../recto-3d trial39 \
    --collect > trial39/summary.json
```

Add `--limit 2` to the prediction command to resume two cubes at a time. Add `--keep` to also keep the 39 byte volumes locally. The detector never passes a predicted volume back into itself. The [adapter](ink_recto39.py) imports the original scorer from the specified checkout.

[Data reconstruction and attribution](https://github.com/Kapersky1337/recto-3d/blob/d81c5bb4185cc5905f910b48c5b86879d31b919a/benchmark/BENCHMARK.md) · [Data terms](../../DATA_SOURCES.md). Angelotti et al., *Vesuvius Challenge – CT Scans of Herculaneum Papyri*, the original surface tracers, vincentl065 and contributors for the Herculaneum ink labels at e5db4e3, Zeel Patel for the test and Recto results, Domenico Russo for Reader V3. No labels, scan crops, detected texts or weights are distributed here. New code MIT and measurements CC BY-NC 4.0.
