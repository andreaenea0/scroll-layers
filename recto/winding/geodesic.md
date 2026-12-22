# Follow a sheet between widely spaced marks

**Ten marks on one XY section**, then trace both ways in Z. On a PHerc. 211 development strip the new trace recovered **100,746 of 122,778** reference positions within four voxels away from the guide. Using local CT evidence gave 79,223. This is a proposed surface for review. The strip, guide locations and parameters were studied with the public reference available.

[Method](geodesic.py) · [PHerc. 211 replay](geodesic_211.py) · [Measurements](geodesic-211.json) · [Next test](#transfer-test-on-pherc-1203) · [Original one-slice method](carry.md)

[Two-mark winding experiment](turn.md). On this strip a turn count and pitch constraint can substitute for several marks. Changing the marked slice can break the trace.

## Local use

Follow the [setup for PHerc. 211](folio-211.md#reproduce) for dependencies, data terms, attribution and optional reader weights. The test uses public 9.362 µm CT, volume 20250821151803, segment 20261028201525-crop1711-lines123-v9. Start at the repository root. Omit the weight option to skip rendering.

```sh
export OPENBLAS_NUM_THREADS=1
python3 -m unittest recto.winding.test_geodesic
python3 -m recto.winding.folio_inputs cache/211 --fetch
python3 -m recto.winding.geodesic_211 cache/211 trial10 --weights cache/argus-v3.pth
```

The comparison writes the guide and three TIFXYZ directories. To fit just the new trace, with no reference mesh or model supplied to the program, run

```sh
python3 -m recto.winding.geodesic cache/211/local.zarr trial10/one.csv review.tifxyz \
    --range-z 8608 9024 --xy-box 2176 2816 4480 4352 --volume-id 20250821151803
```

For another scan give native uint8 ZYX NPY or local Zarr and ordered X,Y,Z marks in a headerless CSV. Keep at least two marks on one XY plane. Use inclusive Z limits divisible by four with the marked slice on that lattice, plus 32 CT slices of margin at each end. Give the XY box as X0 Y0 X1 Y1 with upper limits excluded and extents divisible by four. Keep room for motion. Supply a new output directory. With +Y down, choose the side with brighter material as you follow the marks, using `--bright-side left` (default) or `--bright-side right`.

Mark each tight bend. Between consecutive marks the algorithm expects a curve that progresses along the chord. Split any section that doubles back. Inspect the result over the CT, including turns, dark gaps, seams and the ends of the strip. A surface can change sheets even when it passes every contact check.

## How the guide changes

1. Estimate [XY motion through the volume](carry.md) from local 3D CT orientations. Map a grid from the marked plane onto nearby slices. Accumulate intensity and double-angle tangent evidence in the **moving frame**, with a Gaussian scale of 64 voxels in Z. A steady interface can add up across many sections even if it moves by more than the distance between sheets.
2. In each gap, minimize a path cost combining disagreement with the local tangent, signed evidence for the bright edge, length and changes of slope. The dynamic program keeps one arriving slope at each location, an approximation for the curvature cost.
3. Resample, transport both ways, adjust contrast and smooth the surface while restoring the exact guide points. The report includes orientation tests and nonadjacent segment contacts on integer XY planes. Subvoxel folds and switches can escape these tests.

## Development strip on PHerc. 211

Use ten simulated marks at Z 8816, columns 6, 25, 44, 82, 95, 159, 183, 235, 254, 292, from the earlier 28. These choices used the known shape. The same 468 raw blocks cover a corridor selected with the public geometry. Uncached regions read as zero. Every method receives identical marks and CT and uses the same transport, contrast adjustment and final smoothing.

- **Carry seed** traces in both directions along the local field and uses a spline fallback.
- **Local path** uses the graph search with the guide's local tangent field and a nine-plane intensity average.
- **Aligned path** uses the graph search with the motion-corrected field and intensity. The local and aligned evidence also differ in weighting, smoothing and sample count.

At each Z we find the nearest XY point of the output polyline within the corresponding guide interval. As in [Carry](carry-results.md), score at least 40 voxels in Z from the marked plane (122,778 positions) and also at least 160 away (37,043). The contact count is over 417 integer XY sections.

Method | Within 2 / 4 / 8 voxels | Within 4 | Within 4 at least 160 away | Mean error | Contact pairs
---|---:|---:|---:|---:|---:
Carry seed | 53,921 / 70,459 / 77,426 | 57.39% | 55.08% | 25.94 | 417
Local path | 60,813 / 79,223 / 86,883 | 64.53% | 60.08% | 7.66 | 1,494
Aligned path | 77,294 / 100,746 / 110,843 | **82.06%** | **73.71%** | **3.24** | **0**

All three preserved every mark and had zero opposing triangles and neighboring normals. The aligned grid has 105 × 1,439 vertices and estimated area **2.13 cm²**. The earlier **28** marks with normal transport gave **84.05%** within four, with shorter scoring intervals. This comparison does not measure human annotation speed or establish equivalence.

### Does the rendered ink agree?

Render each output with Argus v3 and compare to the [published predictions](folio-211.md) using the known geometry for correspondence. Each cell gives Pearson correlation over 119,768 interior locations and then over the 92,959 also at least 40 voxels from the guide.

Method | Argus v3 | Reader v4 | S43 20k
---|---:|---:|---:
Carry seed | 0.53015 / 0.50541 | 0.39765 / 0.39320 | 0.39128 / 0.39162
Local path | 0.63109 / 0.58465 | 0.49244 / 0.44646 | 0.47408 / 0.45050
Aligned path | **0.81174 / 0.79150** | **0.66272 / 0.65315** | **0.47983 / 0.46866**

The gain is small against S43. With 28 marks and normal transport, Reader v4 correlation was 0.71255 / 0.71271. Argus shares a reader with the rendering. Other models can also share errors. These are measurements of signal recovery on a published strip. No new reading is claimed. The JSON reports zero-valued CT samples as `missing_samples`. Real zero intensities can contribute to that count.

## Transfer test on PHerc. 1203

We set this test before running the new path method on the [14 previously studied bands](folio-1203.md). Use the same input paths and dependencies as in [Carry](carry.md#fixed-pherc-1203-check).

```sh
python3 -m recto.winding.geodesic_1203 local.zarr PHerc1203/segments/raw
```

- Use all 14 bands in both directions. Give the methods five marks on one plane at X 2560, 2944, 3328, 3712 and 4096. Estimate the bright side once from CT differences across the supplied points. Repeat with the earlier 25 marks. Keep transport and smoothing matched.
- Primary comparison is the pooled **four-voxel hits at least 280 voxels from the guide** with five marks. Require strictly more hits for the aligned path than for the Carry seed. Separately compare the stronger published normal transport with 25 marks. Report both thresholds of guide count and all failures.
- Use the [Carry test's distance and validity rules](carry_transfer.py), including outside points as misses when no usable segment is within tolerance. Check contacts on the sampled rows. The two directions are dependent and these data informed earlier methods. This test can detect failed transfer, with no claim of independent replication.

## Transfer results

**The [primary test](https://github.com/andreaenea0/scroll-layers/blob/d365b19633372e7fedbb2f71a756c5f4504b7e86/recto/winding/geodesic.md#transfer-test-on-pherc-1203) failed.** At least 280 voxels from the only guide, the aligned path recovered 7.25% within four voxels with five marks. The matched Carry seed reached 8.39%. Better tracing on the guide plane alone is insufficient on these deformed sheets.

Method | Marks | Within 2 / 4 / 8 at least 280 away | Within 4 | Within 4 at least 40 away | Within 4 at least 388 away
---|---:|---:|---:|---:|---:
Aligned path | 5 | 13,400 / 27,083 / 55,699 | 7.25% | 14.91% | 6.92%
Carry seed | 5 | 15,663 / 31,346 / 60,701 | 8.39% | 15.49% | 7.63%
Aligned path | 25 | 13,167 / 26,624 / 57,396 | 7.12% | 14.84% | 5.31%
Carry seed | 25 | 12,873 / 25,874 / 55,789 | 6.92% | 14.62% | 5.27%
Earlier normal transport | 25 | 19,211 / 36,865 / 70,594 | 9.86% | 15.16% | 8.13%

The three denominators are 373,722, 1,012,599 and 86,210. With five marks the aligned path wins 13 directions, loses 14 and ties one. With 25 marks it wins 15, loses nine and ties four. In all four matched runs, 20 of the 28 directions reached the XY margin. The maximum mark error was below 0.00004 voxel. No contacts or opposing grid elements were detected in these runs. The [earlier normal control](carry-results.md#transfer-across-14-bands-of-pherc-1203) had contacts in 27 directions. That run lacked the extra smoothing used here. All methods leave much of the target unrecovered.

[New counts for every band, guide and method](geodesic-1203.json) · [Earlier controls](carry-1203.json). For each row, `all`, `far` and `end` correspond to minimum distances of 40, 280 and 388 voxels. Each lists eligible count and then hits at 2, 4 and 8 voxels.
