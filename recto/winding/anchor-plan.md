# Does local smoothing help on separate ink windows?

[Method and original cases](anchor.md) · [Scoring code](anchor_reader.py) · [Frozen cases and label hashes](anchor-sites.json) · [Selection](anchor_sites.py) · [CT alignment](anchor_offset.py) · [Credits and licenses](../../DATA_SOURCES.md)

We fix the following comparison before scoring the 31 additional windows. The method was developed on [30 earlier windows](chart-reader-plan.md). The new windows are spatially separate in the annotation grids. They come from the same scroll and some of the same windings. They are public training labels, possibly seen by the fixed reader. This is a paired test of CT sampling on known annotated areas, with no claim of previously unread text or transfer to a different scroll.

## Two groups on PHerc. 139

* **Native** has 12 regions on four of the original five grids, 652,220 supervised pixels and 289,939 marked as ink. We use plane 14 of the original 9.362 µm labels with the exact [native mesh paths](../reading-plan.json). Their names end in `9.362um.tifxyz`. The versions with the `-t2` suffix have different shapes.
* **Aligned** has 19 regions on four other windings, 1,540,756 supervised pixels and 530,221 marked as ink. We use plane 10 of the public [transferred annotations](https://huggingface.co/buckets/scrollprize/datasets/tree/ink_9um/labels/aligned-scrollprizeorg-21slices). The [dataset README](https://huggingface.co/buckets/scrollprize/datasets/resolve/ink_9um/README.md) links label IDs 016, 017, 029 and 043 to registered winding IDs **029, 030, 045 and 043**. These four use the [T2 mesh paths](inputs.json).

**Selection.** On each grid consider 320 × 320 central windows, with centers at 192 + 32k on each axis and a 192-pixel margin. Require ≥20,000 supervised pixels, ≥2,000 of each class and complete reference support in the evaluation square. Within a winding, exclude centers less than 448 pixels in maximum coordinate distance from a previous test center. Order by decreasing supervision, then row and column. Greedily require centers at least 384 pixels apart in maximum coordinate distance. Include all retained windows. No reader score, ink prediction or new tracer output enters selection. The metadata include the axial block for each center.

## Coordinate check

The transferred labels are on level 2 of the January 2026 2.399 µm surface volumes. These label arrays have 20 samples per T2 grid interval. A T2 vertex corresponds to the center of a group of four January mesh samples in each axis, at fine-grid index 4j + 1.5. Subtract **7.5 label pixels** before dividing by 20. This shift applies only to the aligned group.

We checked the offset before scoring. For each of the four windings take the public 128 × 128 surface-volume tile containing the first test center, level 2, plane 54. Subsample every third pixel, map the registered coordinates through the January transform and sample level 1 of the raw January scan. This uses CT only. The table shows Pearson correlation with the released CT surface tile.

| Registered winding | No shift | −7.5 pixels in row and column |
|---|---:|---:|
| 029 | 0.19400 | 0.99240 |
| 030 | 0.27610 | 0.99522 |
| 045 | 0.26612 | 0.99700 |
| 043 | 0.34218 | 0.99519 |

## Fixed comparison and decision

1. Take a single XYZ landmark at each reference center. Use the same unconstrained [M7 sweep](sweep-plan.md#use-it-outside-the-test) and [three-block connection rule](anchor.md#how-it-chooses-a-surface) as in development. Choose the grid once. Decline if there is no supported vertex within four voxels and report all such cases. Do not select another site.
2. On each accepted grid use both the original triangle positions with the original directions and the locally smoothed positions with recomputed directions. Keep the 384 × 384 support mask, depth order, 17 slices, normalization, model and label-to-sample lookup identical. Each supervised pixel center maps by axial coordinate and angular distance as in the [original protocol](chart-reader-plan.md). Count repeated mappings. Put missing locations below all predicted scores. A completely missing response gives constant-score AP, equal to prevalence.
3. Compute non-interpolated average precision (AP) and AUROC on each accepted window. The primary outcome is the mean AP change over accepted windows with one vote per window. Require both a positive change and strict improvement on **more than half** of accepted cases. Require at least half the sites in **each** group to be accepted. Also report whether both groups individually improve, every loss, all support counts, and the all-site means with declined cases scored zero.
4. As a context check render a separate input directly on the full registered mesh, with direct UV lookup and outward-oriented normals. It uses much more geometry and a different registration. Its score does not enter the decision. Include it even when the point-based tool cannot supply a chart. The raw and smooth comparisons require no geometry from that mesh beyond the one point until scoring.

## Run

Follow the [Reader V4 setup](../stack/layer-plan.md#run) and keep the public datasets under their original relative paths. `datasets` contains `ink_9um/labels`. The script can fetch public input meshes and M7 blocks as needed. For the two new groups the uncropped survey uses 25 consecutive blocks starting at z = 2880. Reuse the same survey path. The full runs download many GB and are CPU intensive.

```sh
python3 -m pip install -r recto/flow/requirements.txt requests
python3 -m unittest recto.winding.test_anchor
python3 -m recto.winding.anchor_sites --labels datasets --fetch cache
python3 -m recto.winding.anchor_offset --fetch cache
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2
python3 -m recto.winding.anchor_reader native scores-native --survey survey --build --fetch cache \
  --labels datasets --weights reader-v4.pth
python3 -m recto.winding.anchor_reader aligned scores-aligned --survey survey --fetch cache \
  --labels datasets --weights reader-v4.pth
```

Use `original` with a fresh results directory to repeat the three-block development comparison. The [original results](anchor-original.json) include a separate first experiment on the larger chart. For that experiment the geometry is the [extended grid](extended.md), and the smoothing rule and layer sampling are the same. Only numerical summaries of the reader experiments are released.
