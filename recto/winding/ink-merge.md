# One editable grid across overlapping searches

The [linking experiment](ink-link.md) selects a sheet in each of 17 coarsely located boxes. A tracer still has to reconcile the grids in the overlaps. Here we will test the harder output of **one surface per papyrus**. At the time of this plan we have the first independent 9B box result, the three [corridor results](ink-window.md), and the previous one-mark scores. No linked or merged results have been examined. These are familiar regions. The box centers provide coarse guidance about the same target, including some information about its shape.

## Planned comparison

Use only the original cameras, surface proposals and ink maps from [Ink Box](ink-box.md) for all 3, 6 and 8 locations on PHerc. 9B, 841 and 500P2, respectively. Do not query ink labels, the reference geometry, marks on the sheet or earlier reconstructions. Freeze the merging implementation before applying it to these data. Choose one common orthographic chart, project candidate triangles into it, choose one owner in each overlapping part and reject incompatible transitions. Return one connected grid at two-voxel pitch and a one-voxel ink sampling with its support mask. If no merged output can be formed score it as a miss. Coverage of the union of all individual grids is not the output.

Compare the following on exactly the same reference positions.

1. Primary. Select with ink and overlap as in [Ink Link](ink-link.md#link-the-boxes), then use the geometric seam rule.
2. Keep the same linked choices and use a simple per-position selection on the common chart.
3. Choose each sheet independently by the original [Ink Box ranking](ink-window.md#fixed-procedure), then apply the same geometric seam rule as in the primary.
4. Use the independent choice in the first requested box alone, the densest coarse cell. Also report the strongest individual linked grid per metric **with hindsight**. This gives an upper bound on choosing one of the selected inputs.

## Endpoints

Take every known reference site at least 16 voxels inside **any** of the requested boxes, once only. No credit for sites outside this mask. Report how many known sites and positives the mask covers. Use [the same triangle and normal-ray scorer](ink-box.md#test) on the grid in native coordinates, including its winding ambiguity check. Use all reference sites in the mask even where the merge rejects the geometry. Report the largest connected reference area, all-site coverage, positive coverage and adjusted average precision on the projected ink scores. Also give the total sites with more than one crossing in the six-voxel guard. Average the three scrolls equally.

* For a useful extension require higher mean largest area and higher mean positive coverage than the strongest linked input for each metric, with a larger area on at least two scrolls. Require overall mean adjusted AP to exceed that of the first box.
* For a benefit from the geometric seam rule require larger mean connected area and no decrease in mean adjusted AP versus the simple merge. For a benefit from linking require the same comparisons against the independent inputs with the geometric seam rule.
* Publish losses and all failures. Verify that exported grids, scores and masks can be read back. Do not interpret absence of conflicting crossings as proof of winding identity.

Original code MIT. [Data and source credits](../../DATA_SOURCES.md). Public measurements CC BY-NC 4.0. No imagery, coordinates of reconstructed surfaces or readings are released.
