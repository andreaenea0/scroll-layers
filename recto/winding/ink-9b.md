# Does the loss on PHerc. 9B extend to other areas?

[All 74 results](ink-9b-results.md) · [Per-site comparisons](ink-9b-sites.csv)

On [HTC682’s 9B panel](ink-panels-results.md#all-regions-including-the-loss), a single coordinate orders the labels surprisingly well. Negative native Z alone reaches 0.769 AP. Even though our Argus v3 pipeline loses the full-panel AP comparison, it ranks nearby ink over background more often than either supplied baseline at offsets of 4, 8, 16, 32 and 64 grid sites. Those checks were exploratory. A test on more sites is warranted.

[Additional comparison with the official STOS weights](ink-9b-stos.md)

## Fixed follow-up

Use the **74 Uniform sites** from [Pray Apostel’s OneSheet 9B v0.5.0](https://github.com/praysimanjuntak/onesheet/blob/7a6afc3e5a8605263a2b0b37460a94c3da871a27/README.md#9b-fixed-74-cube-trial). All 74 have both classes. The 131,525 scored voxels include 19,177 positives. The labels come from registered **Reader v2 pseudo-labels**. They are training targets in a public release, which we reuse only for evaluating frozen detectors. Agreement with the teacher does not establish a correct transcription. No official validation labels are included. Prior training overlap for the readers is possible.

- Use the native 8.640 µm PHerc. 9B CT, volume `20250521125136`, level zero. Give the detector a 256³ uint8 crop with the kit’s 128³ site in the center. This leaves 64 voxels of context on each side. The crops can overlap each other. None intersects the HTC682 panel bounding box. Verify the CT intensity at every one of the kit’s 19,738 paired low-intensity probes.
- Run unchanged [axis-free Ink Cube](ink-panels.md) with each of **Argus v3** and **Reader V4**. Default CPU bfloat16. No axes, normals, reference geometry, site names, positions or labels inside the predictor. Evaluate at the kit’s nearest-even integer voxels so only needed sheets have to be computed. No tile blending or byte quantization here.
- **Primary question.** Does Reader V4 improve mean within-site average precision over Argus v3, as it improved surface AP on the single 9B panel? Require both a higher mean and wins on more than half of all 74 sites. Each site has equal weight regardless of prevalence. Report per-site AP and AUC, and a pooled comparison for context. Pooled scores can exploit differences between sites.
- **Nearby sheets.** Report all 215 ranking triples, from only seven sites. Compare positive scores against the nearby blank from a different segment and against the supplied permuted blank. Ties count half. These rows are highly clustered and the negative sets are identical. A close partner need not be the very next sheet.
- Use the largest threshold that keeps at least 80% of all 19,177 positives for each reader. Count false hits on all 112,348 labelled blanks and the 215 nearby blank partners. Count double recovery for the 37 additional positive–positive pairs. Separately report hits on both sets of 9,869 low-intensity points. They are candidate gaps with unknown ink status, so do not score them as blank papyrus.

## Reproduce

Use the [Ink Cube environment](ink-panels.md). From the root of this repository, with the original weights for each method, run

```sh
python3 -m recto.winding.ink_9b cache sites --fetch --weights cache/argus-v3.pth
python3 -m recto.winding.ink_9b cache sites --fetch --reader-v4 --weights cache/reader-v4.pth
python3 -m recto.winding.ink_9b cache sites --score > argus.json
python3 -m recto.winding.ink_9b cache sites --score --reader-v4 > v4.json
```

[Runner](ink_9b.py) · [OneSheet archive](https://github.com/praysimanjuntak/onesheet/releases/download/v0.5.0/onesheet-9b-74.zip) · [SHA-256](https://github.com/praysimanjuntak/onesheet/releases/download/v0.5.0/onesheet-9b-74.zip.sha256). The runner fetches the pinned inputs with `--fetch`. Allow about 3.6 GB for CT chunks, in addition to the environment, weights and results. Add `--fp32` to prediction and scoring on machines without efficient bfloat16. To resume, rerun with the same arguments. Use a fresh output directory for changed inputs or code. Add `--limit 4` to predict at most four new sites.

Site rows and CT digests follow the `site` array of `uniform.npz` exactly. Credit Angelotti et al. and the [Vesuvius Challenge teams](https://scrollprize.org/data#how-to-cite), Pray Apostel and OneSheet, Domenico Russo for the Reader v2 labels and Reader V4, Thomas and Chicoineau for registration, and ruiconte for Argus v3. [Source terms](https://github.com/praysimanjuntak/onesheet/blob/7a6afc3e5a8605263a2b0b37460a94c3da871a27/LICENSE) · [Data terms](../../DATA_SOURCES.md). Code MIT, derived measurements CC BY-NC 4.0.
