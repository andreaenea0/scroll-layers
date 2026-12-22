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

## Try it on an existing set of Ink Box proposals

Keep the output folders from [the three 9B searches](ink-link.md#try-a-group-of-boxes), including their `level-*.npz` files. No further model inference, download or reference data is required.

```sh
python3 -m recto.winding.ink_join joined a b c
```

Open `joined/surface.tifxyz` over the scan in VC3D. Check seams and both ends of the proposed surface on multiple CT slices. `owner.tif` identifies the source of each vertex, with −1 outside the surface. Its indices refer to `input_indices` in `diagnostics.json`. The latter also contains the overlap and seam statistics and the sources actually used. View `ink.tif` only where `valid.tif` is nonzero. These are the scores transported from the original reader patches. The method does not infer a new score across a gap.

* The [selector](ink_link.py) runs on the input group first. It returns one choice per location or an empty result where no proposal could be made.
* The [merger](ink_merge.py) projects the observed triangles into one orthographic chart. It selects a compatible connected subset, assigns each output point a single source, and uses graph cuts to choose seams. The default tests agreement to 3.5 native voxels and limits reader transfer to two. Unsupported triangles and ambiguous transitions are removed. A distant branch can be cut off. It retains one component.
* A fold that comes back over itself can be impossible to represent in a single view. If the overlap is poor, the merged result can reduce to a single input. Use [the individual outputs](ink-link.md) to review those cases. A shared error on every input can survive the merge.
* `--mode control` assigns the best interior margin before the common cell and reader checks. `--rule independent` changes the input selection only. Run these into separate new directories.

## Reproduce the comparison

Use the CPU setup from the [17-box test](ink-box.md#reproduce-the-17-locations), including the C99 ray scorer, and its original `all-boxes` folders.

```sh
python3 -m unittest recto.winding.test_link recto.winding.test_merge
for name in PHerc0009B PHerc0841 PHerc0500P2
do
    python3 -m recto.winding.ink_join_testbed "$name" all-boxes "$name-joined" --cache cache
done
```

The [testbed](ink_join_testbed.py) reopens and compares exported values before scoring the grids against the annotation. It writes the input scores, merged results and component diagnostics in `metrics.json`. The [synthetic checks](test_merge.py) include a shifted winding, a gradual departure from a shared layer, masks, cameras and exports.

[Join command](ink_join.py) · [Evaluation fixed before the merge](https://github.com/andreaenea0/scroll-layers/blob/e9abdd76fc3267ca1dae031cacc504cd3a03a831/recto/winding/ink-merge.md)
