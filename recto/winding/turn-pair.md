# Two opposite marks and the turn count

**Turn Pair** traces a spiral in raw CT. Supply two opposite XYZ marks on the same face, an enclosing box, the Z range and the number of whole turns before the final half-turn. The marks can be at different heights. The program estimates the winding center, radius limits, edge polarity, layer spacing and winding direction, then writes a continuous TIFXYZ review surface. It assumes the face advances clockwise in XY with +Y down and is approximately star-shaped around the midpoint. It can fail badly when either assumption is wrong.

**Use only with opposite endpoints.** [The shorter arcs failed often](#results). In the worst unflagged case only 12.99% of eligible positions were close to the requested face.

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

## Results

**None of the four robustness targets passed.** Even a displacement by two voxels met the 80% criterion only 7 times out of 12. All 54 attempted fits returned internal geometry. The standalone command would reject eight outputs, all with self-contacts. In the table, rejected outputs receive zero for the pass count, median and mean. The last column is the worst rate among accepted outputs only.

| Test | Pairs | Rejected | Over 80% | Median | Mean | Worst accepted |
|---|---:|---:|---:|---:|---:|---:|
| Original Z 8816 | 1 | 0 | 1 | 87.62% | 87.62% | 87.62% |
| Z 8608 then 9024 | 1 | 0 | 1 | 82.44% | 82.44% | 82.44% |
| Z 9024 then 8608 | 1 | 0 | 1 | 84.60% | 84.60% | 84.60% |
| XY radius 2 | 12 | 0 | 7 | 85.33% | 81.56% | 73.77% |
| XY radius 4 | 12 | 1 | 6 | 80.07% | 73.20% | 59.52% |
| XY radius 8 | 12 | 3 | 4 | 55.90% | 51.47% | 43.30% |
| Shorter arcs | 15 | 4 | 1 | 32.24% | 31.01% | 12.99% |

The original 2.17 cm² development case worked with the midpoint approximation. Shortening both ends by 24 reference columns moved the inferred center enough to select an outward winding with pitch −24. Only 13,265 of 102,138 away positions were then within four voxels. All contact, orientation and ordering checks were clean. Those checks cannot tell that the path is on a different layer. Prefer [explicit winding geometry](turn-mid.md) if the ends are off-center, and compare the entire path against CT.

[All 54 measurements](turn-pair-211.json) include raw hit counts even when the final mesh was rejected. The order of counts is within 2, 4 and 8 voxels. See the [fixed test](https://github.com/andreaenea0/scroll-layers/blob/cf4882f1357362122199ab61258d298e1b1483bb/recto/winding/turn-pair.md#stress-test).
