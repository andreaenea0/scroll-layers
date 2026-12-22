# Choose a reading direction in each virtual sheet

With the same Reader V3, the two sides of a single CT layer can give very different scores. In a development test on nine 192² windows on PHerc. 172 we saw a large difference between reading the two sides. After a half turn in the page, one orientation correlated at **0.7865** with the November map and the other at **0.2918**. Those two figures use the **known** normal sign. Can we recover the useful direction from the CT alone?

[Full-line results](ink-line172-results.md) · [Panel results and position controls](ink-face-panels.md) · [Test on 74 different sites](ink-9b-face.md)

## Method

The experimental `--face` option in [Ink Cube](ink_cube.py) still takes only the raw 256³ crop and a frozen reader. It reverses both page axes before reading each of the two opposed stacks, puts the scores back into the original frame and compares their spatial standard deviations on common support. The weight for the first side is `sigmoid(100 × (sd₁ − sd₂))`. The two sides have equal weight if fewer than ten pixels have all 18 samples. An artifact with high contrast can win, a weak area can favor either side, and both sides can carry a signal. The rule selects a mixture of reader outputs. It cannot establish physical recto. The default method remains available.

We chose the half turn and weight after inspecting the 2024 result and a pilot at row 10,400 and nine column centers 2,200 through 6,040 in steps of 480. Each 192 × 192 test window used a separate centered CT crop with direct continuous layer interpolation at depth zero. Spatial spread, local spread, maximum, uniform averaging and several weighting choices were tried. Uniform averaging gave 0.7350 against November after a half turn and 0.7038 without it. The selected rule gave 0.7882. Those pilot scores are **development results**. The full comparison uses the unchanged 3D scoring path, including integer voxel predictions, trilinear sampling and overlapping tiles.

## Full line comparison

The [earlier test](ink-line172.md) on the 2024 reconstruction **missed** the primary target. Correlations at σ 4 px with the July map reached 0.79832 for mean ±3 and 0.78841 for max ±2. With the November map they reached only **0.70800 and 0.69663**, below the external 0.783 and 0.772. We will retain the original results.

The November map of the 2024 reconstruction is a close match to the upper panel of [ViewsEngineer's public figure](https://github.com/yuichi916/vesuvius-ink3d/blob/770107e72c785aa202f92a31e0ed4d9a7c7f85fc/results/pherc0172_w088.png). Sampling 1,024 pixel pairs on the displayed area gave correlations of **0.85536, 0.99999, 0.74582, 0.65553** in order of scan and release. This identifies the likely displayed reference. It does not establish which exact mask, reference or predicted values generated the [reported metrics](https://github.com/yuichi916/vesuvius-ink3d/blob/770107e72c785aa202f92a31e0ed4d9a7c7f85fc/RESULTS.md#pherc0172--a-line-of-text-from-ct-crops-alone).

Before rendering the complete field with the new option we set these comparisons.

1. Repeat [all four full-line thresholds](ink-line172.md#test) on the same PHerc. 172 strip with `--face`. Require mean ±3 above 0.783 and max ±2 above 0.772 against **both maps**, separately for each reconstruction. The 2024 strip is development data, the 2026 reconstruction is of the same scroll. Also report smooth and local correlations for each third.
2. On [the three labelled HTC682 panels](ink-panels.md), does `--face` improve mean center AP over ordinary Ink Cube and win on at least two of three panels? Use Reader V3 on both sides, then repeat separately with Argus v3. Use all labelled cells and equal panel weights. We have previously evaluated these panels with other variants. No training.
3. Keep the image, mask and offset conventions fixed. Quantities in (1) measure agreement with other models. Neither test establishes a new reading.

## Run

Follow the [CPU setup for the line](ink-line172.md#reproduce). Use a new folder for the panel predictions. Give the path to the downloaded external figure for the optional reference check. Keep `reader-v3.pth` and `argus-v3.pth` separate.

```sh
python3 -m recto.winding.test_face
python3 -m recto.winding.ink_reference172 line pherc0172_w088.png --fetch
for i in 0 1
do
    python3 -m recto.winding.ink_line172 line --scan "$i" --face --fetch --weights reader-v3.pth
    python3 -m recto.winding.ink_line172 line --scan "$i" --face --score --fetch
done
python3 -m recto.winding.ink_panels cache --reader-v3 --fetch --weights reader-v3.pth --output ordinary-v3
python3 -m recto.winding.ink_panels cache --reader-v3 --fetch --weights reader-v3.pth --output face-v3 --face
python3 -m recto.winding.ink_panels cache --fetch --weights argus-v3.pth --output ordinary-argus
python3 -m recto.winding.ink_panels cache --fetch --weights argus-v3.pth --output face-argus --face
```

[Credits and data terms](../../DATA_SOURCES.md). Credit the Vesuvius Challenge, Angelotti et al., the segment and prediction contributors, Domenico Russo, ruiconte, HTC682 and ViewsEngineer. The open scans and derived measurements are [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/).
