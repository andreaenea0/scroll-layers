# Give the tracer one coarse location in the scan

[Ink Window](ink-window.md) selects from 21 reconstructions, given a corridor of boxes picked from annotation coverage. The pattern of boxes is a substantial clue. We will **remove that pattern**. The requested location is a single 64³ cell, roughly 0.6 mm across. The algorithm receives only a rectangular 448³ CT crop centered on that cell, and matching public M7 where available. This is like pointing to a region of interest without choosing a precise sheet. It is still a spatial hint.

The experiments on these scrolls, including the first corridor results on 9B and 841, and the 17 box positions are known. This is a new perturbation and use case on familiar material. The following plan precedes fitting the new boxes or measuring results.

## Selection

Use all known sites of the original [HTC682 native panels](https://github.com/HTC682/ink-in-3d/tree/e6c80d47f83d19d056ad8aad7da31a146c3afa03), without a label filter. Bin the native ZYX positions in fixed cells by taking floor after division by 64. Order cells by decreasing count, then lexicographic ZYX. Walk down the list, retaining a location if it has at least 512 sites and its center is at least 172 native voxels from all previously retained centers. Use every resulting location, including ones entirely without annotated ink at the center. A cell starting at index `k` has center `k + 31.5`, so the 448³ crop starts at `k − 192`. There are **17 crops**. The lower corners in ZYX are

```json
{"PHerc0009B":[[7808,3904,3776],[7744,4032,3968],[7616,3968,3776]],"PHerc0841":[[14720,3776,3264],[14656,3648,3456],[14528,3968,3264],[14528,3776,3392],[14656,3904,3136],[14848,3648,3392]],"PHerc0500P2":[[5376,1664,1152],[5568,1728,1600],[5440,1728,1728],[5312,1664,1344],[5568,1728,1408],[5568,1728,1216],[5312,1664,1536],[5632,1728,1792]]}
```

All fits use eight 256³ tiles with stride 192, covering the whole cube. No point, surface, orientation, prior predictions or labels are supplied. Use the same frozen 21 levels and the same public M7 releases on PHerc. 841 and 500P2. Use CT tilt on 9B. Evaluate the top choice and all three [controls](ink-window.md#fixed-procedure) without changing the order. The first control selects the closest valid level to the balanced center, the second maximizes the box factor only and the third uses ink contrast only. Compare to the union of the three suggestions for coverage only.

## Test

For each crop use [the normal-ray rules](focus-rays.md#what-was-scored) on **all** known sites at least 16 voxels inside the CT crop. This tests where each predicted triangle is in the volume. Count a hit only within four voxels along the reference normal, with absolute cosine at least √0.5 and no ambiguity within six. For adjusted AP sample the original V3 probability at the corresponding UV and require interpolated support above 0.99999. Each missed positive reduces maximum recall. An empty output gets zero. AP and ink coverage are undefined on a crop with no labelled positives. Report these counts separately and retain its geometric score.

Average over locations within each scroll, then over the three scrolls. A successful transfer requires mean adjusted AP **above 0.30** and above both layout-only controls, at least **50%** mean positive coverage, and a higher adjusted AP than the first control on two or more scrolls. To credit the box factor require higher mean adjusted AP than contrast alone. Also report all-site coverage, continuous area, the number of cases below 40% site coverage and every individual result. Multiple overlapping crops cannot be added up as newly segmented area. Different visible surfaces may all carry writing, so even a visually strong answer may miss the designated layer.

[Data and licenses](../../DATA_SOURCES.md) · [Code and detector credits](read-one.md). Original software MIT, public data and derived measurements CC BY-NC 4.0. No imagery, readings or inferred geometry distributed.

## Try the coarse search

Use the [CPU installation](hunt-demo.md#install). From the repository root, choose a new output directory outside your cache. The first run downloads public Vesuvius Challenge scan blocks, the [Reader V3 dependencies and weights](read-one.md) and, for the two M7 scans, registered surface predictions. The search fits and reads 21 sheets. Allow several minutes on a server CPU and more time on a laptop. Check the first result before accepting any material as part of the target sheet.

```sh
python3 -m recto.winding.ink_box PHerc0009B review9 --cell 125 64 62 --cache cache --fetch
```

The example is the first 9B crop above. The three cell indices are in **Z Y X** order. If you have a VC3D position in the volume, use `--xyz '3980,4100,8020'` instead of `--cell 125 64 62` to request that same region. Each XYZ coordinate is divided by 64 and rounded down before any surface is constructed. Supported acquisitions are PHerc0009B 20250521125136, PHerc0841 20250821151531 and PHerc0500P2 20250820143440. Omit `--fetch` to use only cached inputs.

Open `review9/choices/choice-1.tifxyz` in VC3D. Check multiple adjacent CT slices at the edges and center. Use `ink-1.tif` only where `valid-1.tif` is nonzero. Inspect the other choices if the first grid appears to have followed a different layer. You can [select another sheet from a later click](ink-choose.md#pick-a-different-sheet-locally) without running image inference again. For other local scans use [the general box tool](ink-window.md#try-a-local-volume).

## Reproduce the 17 locations

The evaluator requires a C99 compiler. The search itself is Python. The example above can be run without building the C code.

```sh
python3 -m recto.winding.ink_setup cache/villa-reader
export PYTHONPATH="$PWD/cache/villa-reader:$PWD"
cc -std=c99 -O3 -ffp-contract=off -fPIC -shared recto/winding/rays.c -o recto/winding/rays.so -lm
python3 -m unittest recto.winding.test_box recto.winding.test_window recto.winding.test_choose
for name in PHerc0009B PHerc0841 PHerc0500P2
do
    python3 -m recto.winding.ink_box_testbed "$name" all-boxes --cache cache --fetch
done
```

Each output directory contains the eight tile addresses, all attempted levels, the scores and masks for successful fits, choices for interactive review, and a `metrics.json` file from the independent geometry and ink evaluation. The panel determines which locations the evaluator requests. Each call to the search receives only one coarse address and the public scan name. The complete comparison retains overlapping data and can need several GB.

[Search](ink_box.py) · [Evaluation](ink_box_testbed.py) · [Geometry conventions](focus-rays.md)
