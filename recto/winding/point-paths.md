# Is there a connected path back to the mark?

[Point Patch](point-patch-results.md) increased the count of isolated passing cells over One Point joint, on both groups. A set of accurate islands would also pass that comparison. Here we ask whether the cells can be reached from the marked neighborhood **without ever crossing a failed cell**, and whether the nearby labels belong to one connected component.

**[Results](#results)** · [Implementation](point_paths.py) · [Evaluation inputs](one-point.md#reproduce) · [Previous results](point-patch-results.md)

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

## Results

**Both [fixed criteria](https://github.com/andreaenea0/scroll-layers/blob/3c04f9463c7a9ec697ed1353f6aa671be5984c40/recto/winding/point-paths.md#follow-up-test) passed.** Requiring a side-connected path of passing quads back to the marked neighborhood and a 26-connected positive label component gave **6,546 of 13,697 (47.79%)** distant cells to Point Patch, against **3,897 (28.45%)** for Joint on the second group. That is 2,649 additional cells, or 68.0% more. Point Patch won 21 of 27 crops with one tie and five losses. The mean paired difference in rates was +21.06 percentage points with equal crop weights.

The development group gave 5,574 of 11,778 to Point Patch and 3,567 to Joint, with 20 wins, two ties and six losses. The change from 26 to 6 voxel neighbors made no difference in these totals. Allowing all positive annotations increased the isolated passing counts, but the path requirement already removed those extra cells.

Each entry gives **Joint / Point Patch**. The first three count scored cells, pooled across eligible crops. The largest column sums the largest connected component per crop. The last column counts crops with any passing quad touching the central grid vertex.

| Group | Voxel graph | Passing | Connected | Largest | Touching crops |
|---|---|---:|---:|---:|---:|
| first | all | 4,385 / 5,847 | 3,567 / 5,574 | 3,919 / 5,590 | 27 / 27 |
| first | 26 | 4,054 / 5,766 | 3,567 / 5,574 | 3,788 / 5,590 | 27 / 27 |
| first | 6 | 4,054 / 5,766 | 3,567 / 5,574 | 3,788 / 5,590 | 27 / 27 |
| second | all | 4,942 / 7,057 | 3,897 / 6,546 | 4,318 / 6,636 | 26 / 27 |
| second | 26 | 4,500 / 6,773 | 3,897 / 6,546 | 4,211 / 6,598 | 26 / 27 |
| second | 6 | 4,500 / 6,773 | 3,897 / 6,546 | 4,211 / 6,598 | 26 / 27 |

[Full aggregate counts](point-paths.json) include per-crop wins, ties, losses and mean differences. These are sensitivity checks of the same predictions on the same labels. Cells within a crop are correlated.

**Implementation note.** On the first run a parity check stopped the calculation. One reference coordinate differed by 3.55 × 10⁻¹⁵ voxels because we combined two arithmetic steps. We restored the original order of subtraction and addition, kept exact equality as the check and repeated both groups. Every scored Joint row then matched. We also reproduced every original unrestricted isolated passing total. As in [the earlier comparison](point-patch-results.md#reproduction-and-credits), this calculation used lossless local crops with the original rounding parity.
