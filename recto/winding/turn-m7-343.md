# Follow a winding through contacts using two marks and M7

[The first PHerc. 343 test](turn-axis-343.md) failed on this joined winding. The CT-only solver jumped sheets. This follow-up adds the public M7 volume, mixes local surface tangents with CT directions and fits the target and neighboring turns together on an ordered graph. We want to know whether those extra constraints help on either side of the failure.

[Results for all eight cases](turn-m7-343-results.md) · The accuracy target was missed.

## Fit

Use a clockwise, outward winding with one full revolution plus the residual angle between two known marks. The [solver](turn_m7.py) estimates its center from CT. Six dynamic programming paths give a median pilot with a spacing correction. M7 evidence from 17 planes is aligned by motion estimated from CT. An [ordered cut](turn_joint.py) then fits the pilot and both continuations with a minimum gap. The solution is transported up and down in Z, attracted to local M7 ridges and constrained at the marks. An ordering constraint in the central section cannot certify sheet identity elsewhere.

**Development.** On the original 10,272–10,464 slab, the nominal two-mark case reached 29,485/47,580 eligible samples within four voxels with no flags. We selected settings on this area. Even a perfect central curve in development could fail after transport. We are testing propagation as well as the choice of path.

## Fixed adjacent-slab test

This plan and solver precede fitting the two adjacent slabs. We checked reference availability to set the common bounds. The raw blocks are disjoint from the development slab. All three slabs use the same public winding, acquisition, M7 model and reference mesh. This is local transfer, with possibly overlapping model context.

- Use the 20250521140437 native volume at 8.64 µm, XY box [3840,6144) × [3328,5248), CT Z ranges [9984,10240) and [10496,10752). Use public M7 L0 th0.2 dated 20260413222639 in that frame. No training.
- Test 49 planes per slab at step 4, starting at 10,016 and 10,528. Use mesh columns from 328 to 12 with step −0.2 on both slabs. Column 11 is unavailable for one endpoint. A column with zero or multiple increasing Z crossings gives no reference point. Interpolation across missing values is excluded. We retain 77,372 and 77,334 out of 77,469 reference positions, respectively.
- Use all four original endpoint-plane choices on each slab, with indices (24,24), (0,48), (48,0) and (12,36). Score reference samples at least 40 Z voxels from both marks, using the same quarter-turn correspondence check. The denominators are 156,350 and 156,330. Several cases share the same reference points.
- Compare [Turn Axis](turn-axis.md), the M7 median pilot without the joint cut, and the complete solver. Flagged or failed cases count as zero. Report all four flags, hits within two, four and eight voxels, and raw geometry errors when available. Use the same correspondence test and geometry checks for all methods.
- Require the complete method to beat both alternatives on the **pooled four-voxel fraction in each slab**, pass every geometry check in the two nominal cases and reach **at least 50%** pooled across the eight cases. Also report cases reaching 70% and 80% to show whether any are useful without substantial correction. The M7 pilot comparison measures the combined effect of transport-aligned evidence and the joint cut. M7 adds learned evidence unavailable to the CT-only baseline.

## Run

Use the [original XYZ sources](turn-axis-343.md#reproduce) in `cache/343/mesh` and install numcodecs with Blosc support. The [input builder](turn_m7_343_data.py) reads 540 CT blocks and 264 M7 blocks for each slab. Keep several GB free. The [test driver](turn_m7_343.py) prints one JSON record per slab.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -m recto.winding.turn_m7_343_data cache/adjacent 10016 10528
python3 -m recto.winding.turn_m7_343 cache/adjacent cache/343/mesh > adjacent.jsonl
```

Credit to the Vesuvius Challenge and contributors for the CT, M7 and segment `20261007213123-concat_w047-w048_R5B2_z9500-11000`, and to [Erwin Nieuwlaar](https://github.com/Nieuwlaar/pherc343-first-letters). [Source terms](../../DATA_SOURCES.md). Public numerical derivatives CC BY-NC 4.0, original code MIT.
