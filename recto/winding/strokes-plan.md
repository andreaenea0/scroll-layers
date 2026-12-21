# Does an extracted sheet reach nearby hand annotations?

[Scoring code and exact file digests](strokes.py) · [One-point estimator](disk.py) · [Previous benchmark](disk.md) · [Data terms](../../DATA_SOURCES.md)

## Plan set before running either method here

The test starts on unmarked papyrus and evaluates the surface near known ink. The two solvers get identical public M7 cubes and one XYZ position per trial. No ink labels, other XYZ points, normal hints or assisting handles enter the fit. The labels determine **where to test**, so this measures local geometric reach at known positive locations. It cannot test ink detection, discover new writing or prove the whole path followed the same sheet.

All 104 positive stroke groups across eight public canvases enter. We used the point and normal coordinates to fix eligibility and check volume boundaries before scoring. The folds are descriptive. Positions in a canvas are strongly correlated, trials can share a seed and surfaces or regions can overlap other work. Upstream models may have seen related material.

| Data subset | Canvases | Strokes | Test points |
|---|---:|---:|---:|
| PHerc. 500P2, validation transfer | 1 | 19 | 2,883 |
| PHerc. 841, validation transfer | 3 | 36 | 2,440 |
| PHerc. 814, validation transfer | 1 | 5 | 251 |
| PHerc. 139, validation transfer | 1 | 2 | 126 |
| PHerc. 1447 w058 and w060, hand strokes | 2 | 42 | 2,345 |
| Total | 8 | 104 | 8,045 |

**Selection.** Within each canvas, group all ink polylines by scribble ID. Deduplicate identical XYZ points within each group. Take the positive point closest to the group's componentwise median. Select the non-ink point on the same canvas at distance closest to 80 voxels from it. Both choices resolve ties by first position in lexicographic XYZ order. Retain all group points between 24 and 112 voxels from that seed, inclusive. The annotation is a coordinate reference. Transfers can have registration error and the actual ink may be offset from the underlying geometry.

**Primary endpoint.** On each point, intersect the exported float32 triangles with the unit label normal for 24 voxels on either side. Require absolute incidence cosine at least 0.6. A point succeeds if the nearest hit is within two voxels. All misses and rejected surfaces fail. Use the same triangle diagonal and the supplied masks for both estimators. Count a point once. Average point success within each stroke, then average the 104 stroke fractions equally. A positive overall difference with a gain in both the six validation-transfer canvases pooled by stroke and the two hand-labeled canvases pooled by stroke is required to claim that the gain holds in both groups.

Also report pooled counts within one, two, four and eight voxels, intersections over eight through 24, common hits, per-scroll outcomes and numbers of wins, ties and losses. Beyond 24 there is no hit. A missed annotation can reflect rejection or severe error. The original seed-only fused export from [Vesuvius Seed Surface](https://github.com/guge1930702070-ui/vesuvius-seed-surface/tree/e42b250c4f5fdf6091f4dd5e862580d78e997236) uses four-voxel pitch and Scroll Layers [Disk](disk.md) uses two. Both have a 120-voxel projected radius.

## Run

Use the [Seed Surface environment](disk-plan.md#reproduce) including its PYTHONPATH setting. Run from the Scroll Layers root with a C++17 compiler. The first call downloads the annotations and checks selection without fitting a surface.

```sh
python3 -m pip install pyarrow==21.0.0
c++ -O3 -std=c++17 -fPIC -shared -DMEASURE_OUTPUT_MESH recto/stack/atlas.cpp -o recto/stack/output_hits.so
python3 -m recto.winding.strokes results --labels annotations --cache cache --list
python3 -m recto.winding.strokes results --labels annotations --cache cache --build
```

Each JSON contains the canvas index in the file list, the sorted stroke index within that canvas, and hit counts. File digests are verified before use. A missing input is a data error and cannot silently become a zero score.

## Sources

The [HercuLabels library by Yohann Tschudi](https://github.com/dreamskid/herculabels/tree/5375766cc29bae9d96cbdf8e486bb52c489d70a7) provides the [3D annotation files](https://huggingface.co/datasets/Dreamskid/herculabels/tree/fe75de93b3303a15131738fb576b54fee0a64c69/3d). Original annotations are by the Vesuvius Challenge annotation team (20260918 validation split) and Youssef Nader (PHerc. 1447 w058 and w060). Public M7 and scan data are by the Vesuvius Challenge and contributors credited in [Data sources](../../DATA_SOURCES.md). The selected files and derived measurements are [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). The upstream authors retain their rights. Only code and numerical measurements are distributed here.
