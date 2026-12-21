# One point on a labelled CT cube

[Results on both One Point groups](one-point-results.md)

Does [Ink Trace](ink-trace.md) reach the annotated sheet as it moves away from one known point? We use Zeel Patel's [One Point](https://github.com/Kapersky1337/one-point/tree/ba6eef2164b5d771637525a1cb017091282730b9) experiment with complete cells. These are voxelized surface annotations. They are separate from our [ink-labelled transfer set](ink-trace-results.md). This comparison plan precedes the data runs. The reference methods' scores are known and we have run synthetic intersection checks.

## Fixed comparison

1. Reproduce the [first](https://github.com/Kapersky1337/one-point/blob/ba6eef2164b5d771637525a1cb017091282730b9/cubes.json) and [second](https://github.com/Kapersky1337/one-point/blob/ba6eef2164b5d771637525a1cb017091282730b9/more.json) groups separately. Check each TIFF's SHA-256. Start with all 32 and 31 pairs, retaining the original 28 and 27 eligible crops. Use the same one positive voxel nearest the center of the inner box. Reproduce the tangent, independent and joint predictions and score them again with the original code.
2. **Equal CT information** is primary. Both see a 145³ region centered on the same seed. Extend the boundary values of this region by 55 and 56 voxels to meet Ink Trace's input shape. Also measure normal use on a native 256³ crop with access to more CT. Run the existing [tracer](https://github.com/andreaenea0/scroll-layers/blob/183c24931e045fdb17714dfb2b902851e5dc41cf/recto/winding/ink_trace.py) unchanged. It uses no ink reader.
3. Intersect Ink Trace's complete bilinear quads with the same 1,650 evaluation rays. Keep unique depths within ±72. Test the same 768 cells per cube at four corners, four edge midpoints and the center of the specified diagonal. Score against the nearest voxel labelled 1. Label 2 is unknown.
4. **Primary outcome.** Count complete cells with all nine probes within two voxels, pooled across both groups. Keep the denominator defined by the original three methods (11,778 + 13,697 cells). Missing, ambiguous or unknown Ink Trace samples fail on this set. Require more hits than the best of the three original methods. Also report each group, edge lengths over six, one and three voxels, point hits, all attempted cells and common four-way support. Spatially overlapping probes are dependent. A nearby label can belong to a different layer.

## Reproduce

Use the [requirements](ink-requirements.txt) with requests, tifffile and imagecodecs. From the Scroll Layers root, give the [evaluator](one_point_eval.py) a local checkout of One Point at `ba6eef2164b5d771637525a1cb017091282730b9` and authorized data under `CACHE/images` and `CACHE/labels`. The two manifests specify the same filenames under each. One Point's second test normally discards its inputs.

```sh
python3 -m recto.winding.one_point_eval --self-check
python3 -m recto.winding.one_point_eval ONE_POINT CACHE --context shared
python3 -m recto.winding.one_point_eval ONE_POINT CACHE --context native
```

The evaluator verifies the four source and manifest files, imports the pinned reference code and checks the original per-cube and pooled counts. It does not download data. Output order for the four measurements is tangent, independent, joint, Ink Trace.

[Data and licenses](https://github.com/Kapersky1337/one-point/blob/ba6eef2164b5d771637525a1cb017091282730b9/DATA.md#labeled-cubes) · [Surface annotations](https://huggingface.co/buckets/scrollprize/datasets/tree/surfaces/kaggle) · [EduceLab-Scrolls terms](https://dl.ash2txt.org/LICENSE.txt). Credit to EduceLab, University of Kentucky, Parsons et al., [EduceLab-Scrolls](https://doi.org/10.48550/arXiv.2304.02084), the Vesuvius Challenge and the annotators. The evaluation is local, geometry only. Keep the TIFFs and derived scan content private.
