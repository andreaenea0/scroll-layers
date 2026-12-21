# Recovering intermediate sheets on Scroll Between rays

[Scoring plan frozen before running the new solver on the final 14 targets](https://github.com/andreaenea0/scroll-layers/blob/0f133f50902e9121914e8025daf24c35b8cdacc9/recto/stack/intervals.md) · [Per-target counts and errors](intervals.csv) · [Run the experiment](intervals.md#run-on-a-cpu)

On the 14 follow-up targets, the mean absolute error per target falls from **3.7585 to 3.6813 voxels**. Intervals has lower error on ten and higher error on four. Across the same 1,230,939 scored intersections, **7,280 more** land within two voxels and **7,033 fewer** miss by more than eight. This is a modest improvement. Some of the hard cases remain well outside the tolerance for sampling ink.

Each row below gives the result of the original [Scroll Between](https://github.com/HTC682/scroll-between/tree/98a732025d8cf91cda78d758638b38d2959a72ac) solver and our extension, in that order. MAE gives equal weight to targets. Counts pool all rays. The supported rows reuse exactly the upstream acceptance mask for both methods.

| Targets | Mask | Intersections | Mean MAE | Within 2 | Above 8 | Lower MAE for Intervals |
|---|---|---:|---|---|---|---:|
| follow-up | all | 1,230,939 | 3.7585 → 3.6813 | 667,435 → 674,715 | 168,024 → 160,991 | 10/14 |
| follow-up | supported | 819,158 | 2.6883 → 2.6002 | 532,589 → 548,855 | 64,236 → 62,128 | 9/14 |
| development | all | 507,439 | 2.8382 → 2.7316 | 296,099 → 310,935 | 36,565 → 34,957 | 7/8 |
| development | supported | 382,693 | 2.2114 → 2.0976 | 248,841 → 263,881 | 17,347 → 16,759 | 8/8 |
| combined | all | 1,738,378 | 3.4238 → 3.3360 | 963,534 → 985,650 | 204,589 → 195,948 | 17/22 |
| combined | supported | 1,201,851 | 2.5149 → 2.4174 | 781,430 → 812,736 | 81,583 → 78,887 | 17/22 |

### Where the gain comes from

On follow-up rays accepted by the upstream mask, Intervals brings **16,266 more** intersections within two voxels and reduces the count above eight by **2,108**. On the other 411,781 rays the trade-off changes. Subtracting the supported rows from the all-ray totals gives the following post hoc breakdown.

| Rejected by the upstream mask | Scroll Between | Intervals |
|---|---:|---:|
| Within two voxels | 134,846 | 125,860 |
| Within four | 215,698 | 213,764 |
| More than eight | 103,788 | 98,863 |
| Pooled MAE in voxels | 6.0638 | 6.0620 |

The excluded rays account for 4,925 of the 7,033 fewer large misses, but **lose 8,986** close hits. Their pooled error barely changes. The MAE here weights individual intersections equally. The main table weights targets equally. Both summaries can be reconstructed from the CSV using the counts and per-row MAE.

The transfer test on PHerc. 1447 is mixed. On its 46,777 supported intersections, Intervals adds 91 hits within two voxels while adding 215 errors over eight. MAE increases from 3.3521 to 3.3833 voxels. Both PHerc. 139 targets in 52–55 have higher all-ray MAE.

## Each follow-up target

| Scroll | Bracket | Target | Rays | Between MAE | Intervals MAE | Change in count above 8 |
|---|---:|---:|---:|---:|---:|---:|
| PHerc1447 | 58–62 | 60 | 66,355 | 3.9738 | 3.9669 | 110 |
| PHerc0139 | 25–29 | 26 | 82,098 | 2.7701 | 2.7300 | -490 |
| PHerc0139 | 25–29 | 27 | 87,286 | 3.2545 | 3.0652 | -1265 |
| PHerc0139 | 25–29 | 28 | 87,475 | 2.4908 | 2.2097 | -822 |
| PHerc0139 | 38–41 | 39 | 83,909 | 2.8212 | 2.4797 | -1654 |
| PHerc0139 | 38–41 | 40 | 86,130 | 3.0252 | 2.9291 | -123 |
| PHerc0139 | 52–55 | 53 | 135,505 | 2.7808 | 2.8910 | -113 |
| PHerc0139 | 52–55 | 54 | 140,539 | 3.7355 | 3.7480 | 209 |
| PHerc0139 | 47–51 | 48 | 95,864 | 5.6480 | 5.6840 | -694 |
| PHerc0139 | 47–51 | 49 | 92,827 | 7.6069 | 7.4237 | -1406 |
| PHerc0139 | 47–51 | 50 | 38,032 | 2.6367 | 2.5997 | -307 |
| PHerc0139 | 48–52 | 49 | 95,211 | 4.6532 | 4.5522 | -699 |
| PHerc0139 | 48–52 | 50 | 39,819 | 3.7022 | 3.5978 | -379 |
| PHerc0139 | 48–52 | 51 | 99,889 | 3.5199 | 3.6617 | 600 |

The biggest loss by MAE is PHerc. 139 w051 inside 48–52. There the error rises from 3.520 to 3.662 voxels, including 600 extra misses beyond eight. The central target of 47–51 still has a mean error of 7.424 voxels. On PHerc. 1447 w060 the MAE gain is tiny and there are 110 more errors above eight. Neither method has a reference for the two other slots of that bracket.

## Reproduction details

We ran the public comparison code and pinned dependencies with CPython 3.12.10 on a CPU. The upstream solver's all-ray MAE agrees with its published CSV at six decimals on all 22 targets, and all 204,589 misses above eight are reproduced in aggregate. The supported count is 1,201,851 in this run and 1,201,853 in the upstream table, with 81,583 versus 81,585 misses above eight. Both methods above use the local replay of that mask. We cannot identify the cause of the two-count difference from the published aggregates.

The combined pooled MAE is 3.527 → 3.442 voxels. Observations overlap in space and some targets repeat. The comparison measures interpolation at existing mesh intersections and cannot tell how often a completely unknown sheet was found.

## Try a review patch

After the [environment setup](intervals.md#run-on-a-cpu), request a reconstruction of w044 using only its two neighbors and M7.

```sh
python -m recto.stack.interval_review review --public PHerc0139 43 45 --layers 1 --cache cache
```

Open `review/intervals-1.tifxyz` in the PHerc. 139 volume `20250728140407`. Our CPU run wrote 65,884 valid vertices and 58,354 cells. For your own data, replace the public option with `--local A.tifxyz B.tifxyz /data/m7.zarr/0`. Use a co-registered byte-valued thresholded M7 array with the same axis conventions.

The review mask is deliberately stricter than the benchmark. It also requires agreement within three voxels between the two initial Intervals fits and uses HTC682's cleanup and export functions. Inspect masks and local jumps in several CT slices before using any proposal.
