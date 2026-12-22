# Test the public annotations outside the six PHerc. 841 tiles

The [six-tile depth test](ink-depth-results.md) measures 60,213 positions on three meshes. We want to know whether the scores carry over to the **other annotated positions** on the same scan. This rule was set after inspecting the counts, coordinates, old scores and competitor reports, before running the predictor on the enlarged sample.

## Include every eligible vertex

Use the same [20260918 supervision and validation masks, labels and two-mesh mapping](ink_841.py) as in the six tiles. At each step of the 2.403 µm mesh, require both masks, a valid high-resolution position, valid interpolation on the 9.366 µm mesh and a finite surface normal. Run this rule across each complete mesh grid. Keep the mask of original tile positions separately.

| Surface | Count | Ink | Outside the six tiles | More than 128 voxels from all old positions |
| --- | ---: | ---: | ---: | ---: |
| w00 | 60,840 | 13,505 | 29,935 | 12,418 |
| …144552896 | 37,343 | 12,081 | 18,593 | 7,318 |
| …174252405 | 48,604 | 11,017 | 38,046 | 21,480 |
| All three | 146,787 | 36,603 | 86,574 | 41,216 |

The last column uses nearest 3D Euclidean distance on the 9.366 µm scan, measured against the union of **all three** old sets. About 1.20 mm of separation reduces local overlap, though fields of view can still overlap. Also show the full results beyond 256 voxels. Correlated observations on overlapping meshes are not independent test scrolls. We have worked on PHerc. 841 repeatedly. This is a new evaluation of a **frozen** system, with possible overlap with other published benchmarks.

## Compare

Keep the same 256³ crop, stride 192, tent weighting, both directions, CPU bfloat16 Argus v3, no axis or mesh input to [Ink Cube](ink_cube.py). The surface controls which output voxels to request, never which sheet the reader sees. The evaluator takes the largest of the nine probabilities at offsets −4 through +4, plus identical controls centered at −9 and +9. Follow the [independent depth convention](ink-depth.md), rounding probe coordinates to float32 before sampling the output. Report exact center and max ±2 average precision as well.

Primary set is the last column. Require mean centered-band AUROC across the three meshes of at least **0.80**, every individual mesh above **0.70**, and higher mean AUC than both displaced controls. Report **all** eligible positions, the original set, the additional set, and both distance cuts regardless of the decision. Recheck the original centered result to within 0.001 per mesh. Report zeros and ranking on near pairs as diagnostics.

The [rectocube3d](https://github.com/mattmre/usaxsi-scrollprize/blob/0a2619e6ee305d65be7d69a71ffb5da70d7f8166/packages/rectocube3d/README.md) authors report AP on named strips from the same two auto-grown meshes. The exact support of those strips is not established here. We will not rank the systems across different masks. A high score can reflect signal from neighboring sheets. This test makes no statement of eligibility for the separate 3D ink prize.

[Data attribution and limitations](ink-depth-results.md#attribution) · [Vesuvius Challenge open data](https://scrollprize.org/data) · [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). New code MIT.

## Additional control with a known surface

[Papyrus Ink 3D](https://github.com/phantom755/papyrus-ink-3d/blob/d84a604ee971cad4da5df2323e220b5a47653a39/docs/comparison-0841.json) reports mean AUROC 0.86756 for the public Reader V3 maps and 0.83672 for V4 on the six original tiles. On this set the mesh-free Argus maximum above was 0.85724 and the corresponding mean, a secondary measurement, was 0.86653. We know those results. We are still collecting the larger sample. This comparison was added before seeing the extended scores and leaves the original decision rule unchanged.

For each of our five evaluation sets, sample the same six [published TIFFs](https://github.com/phantom755/papyrus-ink-3d/blob/d84a604ee971cad4da5df2323e220b5a47653a39/docs/reference-0841.json) at the same sites. Map each fine-grid coordinate `r` by `((r+0.5)*m/n-0.5)*20-0.5` where `n` and `m` are the fine and coarse mesh dimensions on that axis. Use bilinear interpolation with floating point output. Repeat with +0.5 image pixel on each axis as a sensitivity check. Reproduce the original per-mesh AUROCs and APs to within 0.0001 before interpreting the extended comparison.

Compare unweighted means of AUROC, AP and accuracy on pairs four grid units apart. Keep the frozen maximum over ±4 as primary. Include mean over ±4 as a secondary summary everywhere. Report gains and losses. These are different tasks at inference. The published maps use a surface, while the CT field is computed first and sampled at that surface only by the evaluator. Access to the normal for sampling gives the evaluator substantial information. A ranking comparison does not imply equivalent ability to read a passage.
