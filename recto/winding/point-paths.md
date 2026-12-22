# Is there a connected path back to the mark?

[Point Patch](point-patch-results.md) increased the count of isolated passing cells over One Point joint, on both groups. A set of accurate islands would also pass that comparison. Here we ask whether the cells can be reached from the marked neighborhood **without ever crossing a failed cell**, and whether the nearby labels belong to one connected component.

[Implementation](point_paths.py) · [Evaluation inputs](one-point.md#reproduce) · [Previous results](point-patch-results.md)

## Follow-up test

The original counts and summaries are known. Before using the new connectivity scores we fix the following criterion. The primary outcome is the **connected** count on the second group, using 26-neighbor voxel connectivity of the positive annotations. Require more connected cells than One Point joint, both pooled and in more than half of the 27 eligible crops. Report the first group as development.

1. Reconstruct the complete 33 × 33 grid for each method, including the center band normally omitted in scoring. Call Patel's own Joint growth routine and check the distant rows against its original prediction. Use the same single starting voxel and 145³ CT input. The predictions receive no labels beyond the coordinate of the selected voxel.
2. Use the previous fixed three-control support for distant cells. A passing cell must have known annotations at all nine rounded probes, all nine positions within two voxels of an eligible positive label, and no edge longer than six. Keep the original label search box extending 76 voxels on each side.
3. Restrict eligible positive voxels to the component containing the mark. Test 26-neighbor, 6-neighbor and unrestricted labels. A 6-neighbor connection requires a shared voxel face. A 26-neighbor connection can also pass across an edge or corner.
4. Join passing mesh cells only by shared sides. The **connected** count uses every passing distant cell on fixed support that has a chain of passing cells to one of the four cells touching the central grid vertex. The center band and passing cells outside the fixed support may bridge a path but earn no points. Count each cell only once. Also report the count of passing cells without the path constraint, the largest component by number of scored cells and how many crops have any central passing quad.

This detects breaks that an isolated cell count cannot. Annotation gaps can disconnect a real face, and contacting layers can share a label component. A connected chain does not certify sheet identity. The two voxel graphs test the sensitivity of the result to that limitation.

## Run

After the [original One Point setup](one-point.md#reproduce), run

```sh
python3 -m recto.winding.point_paths ONE_POINT CACHE
```

Credit Zeel Patel for One Point, data splits, controls and scoring, EduceLab, University of Kentucky, Parsons et al., EduceLab-Scrolls, the Vesuvius Challenge and the surface annotators. Original evaluation code is MIT. Keep the CT and annotations local. [Data terms](../../DATA_SOURCES.md).
