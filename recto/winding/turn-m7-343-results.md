# Two marked points still allow a wrong winding

**The test missed its accuracy target.** Joint tracing beat the M7 pilot and Turn Axis on both adjacent slabs. Even the best method reached only **124,290/312,680 (39.75%)** within four voxels, below the required 50%. All eight joint grids passed the geometry checks. One of them recovered only two eligible points.

[Protocol and solver pinned before fitting](https://github.com/andreaenea0/scroll-layers/blob/11b839adc47728ee23cf2d894c717daedc8f8413/recto/winding/turn-m7-343.md) · [Measured counts, errors, flags, timings and digests](turn-m7-343-results.json)

## Eligible points within four voxels

| First Z | Mark positions | Eligible | Turn Axis | M7 pilot | Joint | Joint rate |
|---|---|---:|---:|---:|---:|---:|
| 10016 | nominal | 47,369 | flagged | 18083 | 24124 | 50.93% |
| 10016 | low to high | 45,813 | 1311 | 15627 | 25316 | 55.26% |
| 10016 | high to low | 45,813 | 2920 | flagged | 15784 | 34.45% |
| 10016 | interior | 17,355 | flagged | 6130 | 8634 | 49.75% |
| 10528 | nominal | 47,295 | failed | 18598 | 19874 | 42.02% |
| 10528 | low to high | 45,849 | failed | 19599 | 22350 | 48.75% |
| 10528 | high to low | 45,849 | failed | 2 | 2 | 0.00% |
| 10528 | interior | 17,337 | failed | 7075 | 8206 | 47.33% |

Failures and flagged fits score zero. Both flagged Turn Axis runs in the first slab had contacts and order warnings. All four Turn Axis fits in the second slab reached the box margin. The M7 pilot had one flagged grid and scored **85,114/312,680 (27.22%)** overall. The CT-only baseline scored **4,231/312,680 (1.35%)**. No eligible grid reached 70% or 80%. These are repeated measurements on two parts of one public winding.

## Why the checks can miss a jump

The high-to-low case on the second slab had no contacts, opposing triangles, opposing neighbors or order warnings. Both marked points were matched exactly. Away from the marks the mean distance was **32.0 voxels**, with **2/45,849** samples within four. Enforcing the order of local surfaces does not establish which physical turn the grid follows between the marks. A user should inspect the intervening sections before accepting even an unflagged result.

The ordered method improved the first slab from 25.48% to 47.24% and the second from 28.96% to 32.26%. Both estimates combine the effect of motion-aligned evidence with the joint fit. [Run and attribution](turn-m7-343.md#run). Original code MIT, numerical derivatives CC BY-NC 4.0.
