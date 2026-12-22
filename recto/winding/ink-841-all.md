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

## Known-surface results

We verified all six published TIFFs against their expected SHA-256 digests and reproduced the 12 original per-surface AP and AUROC values to within 2 × 10⁻¹⁶. The extended control is substantially harder for the second mesh. At distances beyond 128 voxels its **Reader V3 AUROC falls from 0.8890 to 0.6451** and V4 from 0.8780 to 0.6794. The primary check on the CT field still requires every individual mesh above 0.70. These control measurements leave that threshold unchanged.

| Sites | V3 AUROC | V4 AUROC | V3 AP | V4 AP | V3 local pairs | V4 local pairs |
|---|---:|---:|---:|---:|---:|---:|
| Beyond 128 | 0.81666 | 0.81913 | 0.74648 | 0.72633 | 0.81969 | 0.79654 |
| Beyond 256 | 0.79780 | 0.79105 | 0.73243 | 0.72587 | 0.77909 | 0.75101 |
| Outside six tiles | 0.85096 | 0.83575 | 0.72062 | 0.68126 | 0.81187 | 0.77977 |
| Original six tiles | 0.86756 | 0.83672 | 0.77228 | 0.73072 | 0.83604 | 0.81606 |
| All | 0.86713 | 0.84614 | 0.75266 | 0.71619 | 0.82806 | 0.80289 |

These are equal means over the three masks. Neighbor comparisons use one horizontal or vertical displacement of four fine mesh steps and opposite annotation values, with half credit at ties. The [full breakdown](ink-841-maps-results.json) includes individual masks, counts and both half-pixel alternatives. [Original protocol](https://github.com/andreaenea0/scroll-layers/blob/97b96c53465cbdf7d6cad87c2bedd1e1cc1deef8/recto/winding/ink-841-all.md) · [Control rule](https://github.com/andreaenea0/scroll-layers/blob/3dee64ace3ec0b170ac69b3090c8100745f237d7/recto/winding/ink-841-all.md#additional-control-with-a-known-surface)

## Reproduce

Follow the [CPU setup](hunt-demo.md#install) with Python 3.12. Use a new folder for the 317 native crops and keep one precision setting. The separate `prepare` stage exports floating point positions and unit normals in `queries.npz` and the annotations in `labels.npz`. Only the former controls the list of outputs requested from [Ink Cube](ink_cube.py). The map comparison uses the latter.

```sh
python3 -m recto.winding.ink_setup cache/villa-reader
export PYTHONPATH="$PWD/cache/villa-reader:$PWD"
python3 -m recto.winding.ink_841_all prepare wide --cache cache --fetch
python3 -m recto.winding.ink_841_maps wide --cache cache --fetch > known-maps.json
python3 - <<'PY'
from recto.winding.ink_argus import argus_checkpoint
argus_checkpoint("cache/argus-v3.pth", fetch=True)
PY
python3 -m recto.winding.ink_841_all infer wide --cache cache --fetch --weights cache/argus-v3.pth
python3 -m recto.winding.ink_841_all score wide > known-sites.json
```

[CT calculation](ink_841_all.py) · [Six-map control](ink_841_maps.py). Inference processes up to 1,796 distinct 128³ raw blocks, about 3.77 GB before caching overhead. Use `--limit 8` on the inference command to compute no more than eight missing cubes. Rerun the same command to resume. Omit `--fetch` with a populated local cache. The normal profiles contain 3,963,249 final values after merging 9,337,905 contributions. In our run all 146,787 positions, normals, labels, coordinates and tile IDs agreed exactly between the Zarr interface and an independent decode of the mask shards.
