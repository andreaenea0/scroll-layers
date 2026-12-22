# Turn Axis · two marks on PHerc. 211

[Turn Axis](turn_axis.py) recovered at least 80% of eligible positions within four voxels on **28 of 36 reserved pairs**. [Turn Pair](turn_pair.py) did so on **3 of 36**. These are repeated trials on [one published strip](folio-211.md), with the same simulated marks and CT window for both methods.

[Case records](turn-axis-results.json) · [Evaluation](turn_axis_testbed.py) · [Synthetic checks](test_turn_axis.py)

## Why the axis matters

Turn Pair assumes roughly opposite ends and uses their midpoint. Trimming the arc stresses that assumption and can move the midpoint away from the core. Turn Axis intersects local layer normals in a motion-compensated CT section. The median dominant wavelength on 145-voxel profiles across the layers estimates spacing. This window gave center (3414.47, 3778.67) and spacing 18.29 voxels.

The caller supplies ordered XYZ marks on one sheet, an XY box, a Z range and a turn count. Here the path runs clockwise with Y down for one full turn plus the remaining angle. Folds that reverse angular direction violate this model.

The marks follow CT motion to Z 8816, midway through the 8608–9024 range. An approximate [polar search](turn.py) with 1,024 rays per revolution tests both edge polarities and both inward and outward growth. After selecting signs by path cost, it tries shifts of ±0.45 spacings at oblique ends. It ranks candidates by winding order, then by CT strength with penalties for irregular spacing and shifts. It transports the contour through Z, adjusts to local contrast and restores both marks.

## Results

| Set | Method | Failed | Flagged | ≥70% | ≥80% | Hits within 4 / eligible |
|---|---|---:|---:|---:|---:|---:|
| Development (54) | Turn Pair | 0 | 8 | 31 | 21 | 3,875,573 / 6,462,272 (59.97%) |
| Development (54) | Turn Axis | 0 | 0 | 54 | 54 | 5,692,380 / 6,462,272 (88.09%) |
| Reserved (36) | Turn Pair | 0 | 7 | 8 | 3 | 1,372,514 / 3,378,676 (40.62%) |
| Reserved (36) | Turn Axis | 4 | 2 | 30 | 28 | 2,412,433 / 3,378,676 (71.40%) |

Use valid reference samples between the selected columns **at least 40 voxels in Z from both marked planes**. For each sample the [scorer](turn_211.py) considers segments on the same slice whose angular midpoints lie within a quarter turn, using unwrapped angles around (3400, 3660). A hit requires XY distance ≤4 voxels to the nearest such segment. The threshold columns count cases. The last column pools samples. **Failures and flagged fits get zero hits and retain their denominators.**

Four reserved Turn Axis fits reached the 16-voxel box margin. Two others triggered winding order and contact checks. The remaining 30 reached 76.17–89.07% individually. The exporter checks contacts on 417 integer Z slices and inspects local triangle orientations. Passing these tests cannot exclude a sheet switch.

On the 36 reserved pairs Turn Axis scored more hits in 29 cases, tied in one and lost in six. Both methods returned unflagged grids on 24 pairs. Turn Axis led on 23 of those, with 86.05% pooled agreement against 53.45% for Turn Pair. On `reserved_0_2`, Turn Pair led by 116 hits out of 89,257.

**Development.** The [54 original pairs](turn_pair_testbed.py) include three endpoint placements, 12 pairs per XY displacement radius of 2, 4 and 8 voxels, and 15 trimmed arcs. With nominal marks at Z 8816, Turn Axis recovered 108,547 / 122,778 (88.41%) against 107,576 / 122,778 (87.62%) for Turn Pair. That 105 × 1,478 Turn Axis grid spans 2.18 cm².

**Reserved.** We fixed the method before scoring 36 further pairs (seed `86497031`). We sampled mesh columns 6–292 in steps of 0.2, trimming 1–119 steps per end, with distinct trim lengths excluding 40 and 80. The 61 distinct endpoint columns are disjoint from the development set. We drew interior Z rows and XY directions independently, with 12 pairs per displacement radius of 0, 4 and 8 voxels. All cases cover overlapping parts of this strip. The reference informed the strip, development settings and sparse CT footprint (117 XY blocks repeated over four Z blocks, zero elsewhere). These trials measure sensitivity to mark placement. In a [transfer test on PHerc. 343](turn-axis-343.md#transfer-result), both methods failed on the primary pair. Ink readability remains untested here.

## Reproduce

We used Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0, OpenCV 5.1.0, tifffile 2026.12.12, imagecodecs 2026.11.11, Zarr 3.4.2 and numcodecs 0.17.1. Review the [data terms](../../DATA_SOURCES.md) before fetching. [Input setup](folio_inputs.py) checks 936 MiB of raw CT, the XYZ grid and three prediction images. Geometry fitting uses no ink scores or model weights.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -m recto.winding.test_turn_axis
python3 -m recto.winding.folio_inputs cache/211 --fetch
python3 -m recto.winding.turn_axis_testbed cache/211
python3 -m recto.winding.turn_axis_testbed cache/211 --baseline
python3 -m recto.winding.turn_axis_testbed cache/211 --extra
python3 -m recto.winding.turn_axis_testbed cache/211 --extra --baseline
```

Append `--case reserved_4_0` to an `--extra` run for a single pair. Sum `away.hits[1]` only for unflagged successes. Sum `n` over every case.

For a TIFXYZ grid, supply two headerless native X,Y,Z rows on the four-voxel Z lattice and a fresh output directory.

```sh
python3 -m recto.winding.turn_axis cache/211/local.zarr ends.csv axis.tifxyz \
    --range-z 8608 9024 --xy-box 2176 2816 4480 4352 --turns 1 --volume-id 20250821151803
```

On one CPU thread with cached blocks and a sparse reader the nominal fit took 31.55 s including motion estimation. This excludes input verification, scoring and export. Peak process memory was 767 MiB. Reusing motion and orientation fields, the 36 reserved fits with scoring took 430.54 s for Turn Axis and 380.84 s for Turn Pair.

Credit to the Vesuvius Challenge for PHerc. 211 scan `20250821151803` (9.362 µm) and segment `20261028201525`, and to [Priyank Aranke](https://github.com/priyankaranke/vesuvius-studio-multiscroll-cpt) for the PHerc. 211 work. Our resampled comparisons are [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). Original software is MIT.
