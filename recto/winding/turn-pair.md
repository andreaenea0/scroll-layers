# Two opposite marks and the turn count

**Turn Pair** traces a spiral in raw CT. Supply two opposite XYZ marks on the same face, an enclosing box, the Z range and the number of whole turns before the final half-turn. The marks can be at different heights. The program estimates the winding center, radius limits, edge polarity, layer spacing and winding direction, then writes a continuous TIFXYZ review surface. It assumes the face advances clockwise in XY with +Y down and is approximately star-shaped around the midpoint. It can fail badly when either assumption is wrong.

[Code](turn_pair.py) · [Synthetic tests](test_turn_pair.py) · [Real CT tests](turn_pair_testbed.py) · [Explicit winding geometry](turn-mid.md)

## Local use

Follow [Turn setup](turn.md#reproduce). The example uses its same two endpoints, scan window and Z range.

```sh
python3 -m unittest recto.winding.test_turn_pair
python3 -m recto.winding.turn_pair cache/211/local.zarr trial2/ends.csv pair.tifxyz \
    --range-z 8608 9024 --xy-box 2176 2816 4480 4352 --volume-id 20250821151803 --turns 1
```

Choose opposite positions across a turn, at least 128 voxels apart. The input is two headerless native X,Y,Z rows, ordered along the clockwise path. Both heights must be on the four-voxel lattice of the chosen Z range. The standalone command refuses to export if the contact, ordering or orientation checks flag the fit. Check the original CT through each bend and across the full height anyway. Even clean checks can miss a sheet switch.

## How it works

1. [Transport both ends](turn-mid.md) with CT motion to the middle of the Z window. Take the midpoint as the center. Search from 6% to 125% of the projected end-to-end distance. Use 1,024 rays per turn by default.
2. Measure CT profiles along both local normals after averaging across 17 tangential positions in the aligned section. Test both edge polarities and both signs of pitch. Look for an edge within five voxels of the marked face, then a strong edge of the same sign 10–42 voxels away. Use the average inter-edge distance across the two ends. These settings are intended for the roughly 9 µm scans.
3. For each feasible hypothesis fit the entire [pitch-constrained spiral](turn.md). Prefer the fewest ordering violations between successive turns, then the greatest mean CT edge evidence along the path. Store the alternatives for inspection. Transport and refine the best contour as in [Turn Mid](turn-mid.md).
4. The nominal PHerc. 211 development case at Z 8816 used an estimated pitch of **17.5 voxels** and achieved **107,576 of 122,778** reference locations within four voxels away from the guide. The same strip with [explicit winding geometry](turn-mid.md#returning-to-the-five-original-guide-sections) reached 108,215. The gain here is a reduction in required inputs.

## Stress test

This is **one development strip**, PHerc. 211 public mesh 20261028201525. Its CT cache footprint and bounding box are reference-informed. We have seen the nominal case, both opposite-height cases and exploratory displaced marks on the middle section. The following [test](turn_pair_testbed.py) specifies new perturbations before scoring those whole surfaces.

```sh
python3 -m recto.winding.turn_pair_testbed cache/211
```

- Report the nominal case, an endpoint on each extreme Z section in either assignment, and 12 further pairs per XY error radius of 2, 4 and 8 voxels. Both nominal points are displaced by that radius in independent uniformly sampled directions at Z 8816. Use seed 763916.
- Shorten the traced interval at either or both ends by 0, 8, 16 or 24 reference mesh columns. Include all 15 nontrivial combinations. Only the two resulting end marks are used. Keep the assumed final half-turn and let the inferred center move. Score just the corresponding reference subarc.
- Measure within four voxels at positions at least 40 voxels in Z from both endpoints, with the [original fixed scoring frame](turn.md#pherc-211-development-comparison). Count missing, failed or rejected outputs as zero. Report all fits, including internal flags. At each perturbation scale and for the shortened arcs, check whether at least **10 of 12** or **12 of 15** respectively exceed 80% away coverage. These are sensitivity tests on the same underlying material.

[Angelotti et al. and the Vesuvius teams](https://scrollprize.org/data#how-to-cite) supply the CT and reference mesh. See [data sources](../../DATA_SOURCES.md). Our code is MIT. Derived measurements are CC BY-NC 4.0.
