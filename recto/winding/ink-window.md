# Which written layer passes through these rough boxes?

Our [automatic sheet selection](ink-span-results.md) missed the designated surface completely on two of three panels. A [precise mark](ink-phase-results.md) helped considerably. Can a tracer give just **a group of CT boxes through which the sheet passes**, without picking a point on the correct layer?

The boxes are a strong spatial hint. This is like brushing a wide corridor where one wants to trace. We will reuse the exact 5, 19 and 12 tile positions derived from coverage for the earlier HTC682 comparison. We know those results, the clicked positions from previous work and the rough ranges of an integrated CT coordinate in the selected boxes. This plan precedes the new reconstructions and scores. The procedure never receives the locations **within** the boxes, the reference normals, click, labels, or previous trials. The boxes alone give away much more information than the bounding volume. Results cannot establish a search from an arbitrary location in a scroll.

## Fixed procedure

1. Estimate the layer normal in each CT cube and integrate a shared depth coordinate using Ink Span. For each cube, sample the coordinate on an 11³ lattice spanning ±94 native voxels about its center. Take the interval from minimum to maximum. Let the starting level be the midpoint between the **largest minimum** and the **smallest maximum**, even if they cross. This balances how far the estimated page must reach to meet every requested box.
2. Enumerate levels centered there, in steps of six through ±60 integrated voxel units. At each level construct an internal starting location near the mean tile center in the two tangent coordinates. Use only locations with CT support. Use the existing Ink Slope and phase correction at each location, with M7 for 841 and 500P2, CT tilt for 9B. No stability guard. Remove the local pull to the internal point in the final correction. No human mark needs to be interpolated. Keep a single connected grid with support in the input tiles. Keep failures in the record.
3. Read each resulting sheet with the direction-aware Reader V3 of [the one-mark experiment](read-one.md). Compare how consistently ink-like contrast is visible across a page. At each pixel at least 12 pixels inside the valid mask, measure the squared difference of the score smoothed at standard deviations 3 and 24 pixels. Ignore invalid samples in the convolution by dividing by the smoothed mask. Cap each contribution at 0.25. For the box coverage factor, count valid surface pixels in each 192³ interior, saturating at 1,024 per box. Average these fractions over all boxes.
4. **Primary choice.** Maximize the sum of those contrast contributions times the fourth power of the box coverage factor. Use the closer level to the starting level to break ties, then negative before positive. Two controls are the closest successful level, and the level with highest box coverage alone with the same tie rules. Also report contrast alone. This is an attempt to find writing across adjacent boxes. A different sheet can contain writing too.
5. For a secondary list of three choices, follow the primary ordering. Skip a sheet that agrees within four native voxels with an earlier one on over half the smaller support, measured at corresponding lattice sites. Report the ink coverage of their union. No combining scores by proximity to the reference.

## Decision

Use the original [panel correspondence](ink-phase.md#locked-transfer-and-comparison), the same 522,481 eligible vertices and 135,310 positives, radius four, equal panel weights. The primary output is **one grid**. A missing output earns zero. Require mean adjusted AP above both previous automatic baselines, Ink Span (0.05441) and independent Reader Support (0.07505), and higher adjusted AP than Ink Span on two or more scrolls. Also require at least 25% mean positive coverage. Report continuous area, distance beyond eight, the per-scroll results, losses and the rank of the highest-coverage proposal. Keep all methods and thresholds fixed after seeing results. To claim value from the new ink ranking, require its mean adjusted AP to exceed both layout-only controls. The older automatic controls used Reader V4 and no M7. Their comparison to this pipeline combines multiple changes.

[Data and licenses](../../DATA_SOURCES.md) · [HTC682 contributor credits](https://github.com/HTC682/ink-in-3d/blob/e6c80d47f83d19d056ad8aad7da31a146c3afa03/SOURCES.md). Public data and reported measurements under CC BY-NC 4.0. No imagery, private labels or new readings will be distributed.

## Try a local volume

Use the [CPU installation](hunt-demo.md#install) with a native uint8 Zarr array and a JSON list of integer origins in **Z, Y, X** order. Each origin specifies the low corner of a 256³ CT box. For example, `[[1024,2048,2048],[1024,2048,2240]]` requests two overlapping boxes. Choose boxes on the same piece of papyrus and include overlap. Keep the requested volume small. Each additional box can increase the bounding volume and the reader's memory use.

```sh
python3 -m recto.winding.ink_window scan.zarr/0 boxes.json review \
    --cache cache --fetch-weights --volume-id 20250821151531
```

Replace the example volume ID with your acquisition ID. Omit `--fetch-weights` after the initial setup. For an optional locally registered field, supply `--m7 m7.zarr/0` only if acquisition, origin, axes, pitch and dimensions match the CT. A matching shape alone cannot ensure registration.

Open `review/choices/choice-1.tifxyz` in VC3D. Check the CT on both sides of the grid, particularly where sheets touch. `ink-1.tif` and `valid-1.tif` give the corresponding score map and its support at twice the grid sampling density. Zeros outside support are placeholders. `selection.json` includes the ranking and any geometric failures. Up to two further grids appear alongside the first one. These are suggestions. Several can represent the same layer, and a crisp pattern in the wrong layer can win.

## Reproduce the fixed comparison

```sh
python3 -m recto.winding.ink_setup cache/villa-reader
export PYTHONPATH="$PWD/cache/villa-reader:$PWD"
python3 -m unittest recto.winding.test_window
for name in PHerc0009B PHerc0841 PHerc0500P2
do
    python3 -m recto.winding.ink_window_testbed "$name" "$name-window" --cache cache --fetch
done
```

The [testbed](ink_window_testbed.py) sets aside the annotations during fitting and records the boxes, all proposals and the score of each in `results.json` and its sibling files. The [search](ink_window.py) can also be run on the saved `boxes.json` with the local volume alone, using the matching M7 input for 841 and 500P2. Scores use [adjusted AP](ink-phase.md), with every missed positive lowering maximum recall. The primary proposal is the first entry in `decision.order`. Files for all 21 levels are retained locally and may require several hundred megabytes per experiment.
