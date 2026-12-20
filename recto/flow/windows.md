# Follow-up evaluation of anchored profile flow

[Results for all 36 follow-up regions](results.md) · [Per-case numbers](results.json)

This protocol and the [solver](solve.py) are being released before running GrowPatch on these [36 new input strips](windows.json). The approved input hashes have been checked. The [first 24 regions](../reading.md) were used in development, including the decision to use raw CT for very low M7 support.

## Two separate questions

1. **Primary, geometry.** Does [flow](README.md) improve the mean tapered score over GrowPatch on 30 spatially selected extensions? Test six per winding on PHerc. 139 w035, w039, w040, w041 and w044. Weight each window equally. Count covered points within two voxels separately. Report per-case wins and losses and the fraction missed or farther than half the nominal winding spacing.
2. **Secondary, ink.** Does the same solver change mean Reader V4 average precision on the six further annotated areas? All six are on w040. Report the same geometry outcomes for these six separately. The network may have seen the labels during training. This measures agreement with existing annotations, and the sample is small.

Use the same GrowPatch coordinates as the starting point for the original and the corrected render in each pair. The existing [persistent correction](../carry.md) will be an additional comparison. Other method comparisons are exploratory. Use the fixed solver defaults for all the cases, including difficult or low-signal inputs. Count an unrecoverable failure as zero on that method after resolving input or infrastructure errors. Failure to grow a proposal scores zero for all methods that depend on it. Keep every selected case.

## Inputs

Use the [five public meshes](../reading-plan.json), 224 × 224 window, 47.46 µm model grid and recto orientation in the [original ink protocol](../reading-plan.md). The measured band is 120 rows by 40 columns. The adjacent 120 × 120 square is held out. Active rectangles are disjoint from one another and the 24 earlier active rectangles within each winding. Unused outer margins can overlap. This tests additional locations on the same scan. It does not test transfer to a different scan.

**Annotated group.** Exclude the earlier active rectangles. Evaluate candidate centers at multiples of 16 native pixels with a full 384-pixel reader crop. Count supervised ink P and supervised background B in the 320 × 320 central square using exact pixel counts. Require P and B of at least 6,000 each. Round the native center divided by 20 and by the model step to the nearest grid coordinate. Subtract 112 on both axes to get the window origin. Require the canvas to fit and the active rectangle plus a two-cell border to be valid. Rank by P × B / (P + B), breaking ties by row then column. Greedily exclude overlapping active rectangles. This gives six additional areas on w040. We checked availability at several sizes and kept the original geometry and reader sizes.

**Spatial group.** Exclude both the old rectangles and the six new annotated rectangles. Use only the validity mask for the remaining selection. For each winding, start NumPy's default generator with 20261220 plus the numeric winding. Draw uniformly among the valid window origins in row-major order. Remove intersecting active rectangles and repeat until six have been selected. See [the executable selector](windows.py).

## Reproduce the input strips

Use the [upstream benchmark revision](https://github.com/nestorvfx/RectoLocalScrollSolvers/tree/54435f432b755469c4214105037507f667dd18f9) with its Python dependencies and an additional checkout of Scroll Layers. Set `BENCH` to that upstream root. Mirror the five `mesh` folders from [the open bucket](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/index.html) under `MESH` with their key paths intact.

```sh
PYTHONPATH="$BENCH/benchmark:$BENCH" python recto/flow/windows.py "$MESH" out-windows
```

The program generates the assessment arrays separately and verifies the 36 input hashes. Only the files under `out-windows/inputs` are given to the tracer. Use the [GrowPatch instructions](../refit.md#reproduce-one-trial-or-the-full-set) with one thread and the frozen M7 volume, then [run the solver](README.md). Score both results with the [official benchmark routines](../reading.md#reproduce-the-reader-comparison) using nominal spacing 13 × 9.4 / 9.362. The score tapers from full credit at two voxels to zero at half that spacing.

For the annotated group, repeat the [original reader comparison](../reading-plan.md#trace-and-render) unchanged. Use native CT and VC3D's 28-layer flipped rendering. Feed the central 17 layers numbered 6–22 to the same frozen Reader V4. Use one fixed lookup from the original GrowPatch grid for all methods. Match after inference, retaining all supervised pixels, including repeated indices and any boundary matches.

[Data attribution and terms](../../DATA_SOURCES.md)
