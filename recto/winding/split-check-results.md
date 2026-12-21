# Locating the disputed turn of PHerc. 139

In the block identified in [Villa #3076](https://github.com/ScrollPrize/villa/issues/3076), two reconstructions sometimes disagree about where a sheet lies. Both CT acquisitions showed a separated peak by our proposal alone on **750 of 2,966** comparable rays where the predictions differed by more than eight voxels. Both showed one by the registered w046 alone on **216**. The two scans supported both traces on 582 and neither on 720. The remaining 698 had different outcomes in each scan.

A separated band of material can belong to a different turn. Two peaks on a ray can make both proposals physically plausible. The test cannot establish which route continues the same sheet or justify replacing w046.

[Fixed comparison](https://github.com/andreaenea0/scroll-layers/blob/cd4c6aed242fcf1a303a3b05a7ee6e6f8992c147/recto/winding/split-check.md) · [Geometry before CT scoring](split-check.md#geometry-already-measured) · [Code](split_check.py) · [All counts](split-check.json)

## Primary comparison

The proposal was built from w045, w047 and M7 without w046 coordinates. Geometry and previous CT experiments in this area were known when the comparison was specified. Each ray follows a local w046 normal. An entry counts rays with a qualifying peak within four native voxels of the stated positions. This is the common set, with the original 9.362 µm acquisition down the left and the separate 1.129 µm acquisition at level 2 across the top. The low-run cutoff is 65.

| Native / fine | Neither | w046 only | Proposal only | Both |
|---|---:|---:|---:|---:|
| Neither | 720 | 39 | 68 | 25 |
| w046 only | 66 | 216 | 8 | 34 |
| Proposal only | 123 | 13 | 750 | 70 |
| Both | 41 | 87 | 124 | 582 |

On this common set, one acquisition exclusively favored w046 and the other exclusively favored the proposal on 21 rays. Native CT also supplied the input to the segmentation predictor. The other acquisition has different intensity statistics, an incomplete field of view and potential residual alignment error. The two observations of the same papyrus are dependent, as are nearby rays.

## Each acquisition on its own valid rays

Each row partitions into its first four peak outcomes. The final two columns count support at the midpoint between **w045 and w047** and the presence of any qualifying peak anywhere inside that interval. At separations up to eight, one peak may cover both predictions.

| Scan | Distance between predictions | Rays | Neither | w046 only | Proposal only | Both | Midpoint | Any peak |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| native | ≤2 | 7,519 | 3,261 | 220 | 101 | 3,937 | 3,403 | 4,875 |
| native | >2 to 8 | 3,191 | 1,497 | 206 | 479 | 1,009 | 1,270 | 1,953 |
| native | >8 | 3,691 | 1,010 | 390 | 1,292 | 999 | 1,479 | 3,102 |
| fine | ≤2 | 6,183 | 2,962 | 196 | 90 | 2,935 | 2,512 | 3,750 |
| fine | >2 to 8 | 2,438 | 1,267 | 178 | 303 | 690 | 850 | 1,356 |
| fine | >8 | 2,966 | 950 | 355 | 950 | 711 | 1,064 | 2,361 |

The number of peaks depends on contrast and clearance from the two flanks. A prediction close to one flank can lose support for this reason alone. Repeating the primary comparison at both other cutoffs gives the following diagonal counts out of the same 2,966 rays.

| Cutoff | Both scans w046 only | Both scans proposal only | Both scans support both | Neither scan supports either |
|---:|---:|---:|---:|---:|
| 50 | 169 | 672 | 414 | 1,089 |
| 65 | 216 | 750 | 582 | 720 |
| 80 | 267 | 738 | 776 | 452 |

## Visit both alternatives in VC3D

```sh
python3 -m recto.winding.split_check cache --fetch --review visit
```

Open the native volume `20250728140407` and import `visit/pairs.json` as point collections. The same point number in the blue and orange collections marks the two choices on one ray. Use `visit/pairs.csv` for their distance and the two scan outcomes. Inspect neighboring slices from a clearly separated section into the contact. Reject a route if it crosses to another sheet. Keep unresolved contacts open.

This review list was added after the scoring plan. At cutoff 65, group four-connected w046 grid vertices with the same pair of outcomes. Take the nearest member to each group's centroid in grid coordinates. The largest 20 of 1,521 groups contain 496 rays in total. The file contains just 20 pairs, including ambiguous regions. These are inspection priorities, with no independent human check yet. A local replay verified both point collections against all 20 CSV pairs.

[Inputs and attribution](../../DATA_SOURCES.md) · [CT and derived measurements under CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). Credit Angelotti et al., *Vesuvius Challenge – CT Scans of Herculaneum Papyri*, the Vesuvius Challenge, the winding annotators and the M7 authors. Changes include interpolation, local intersections, peak detection, aggregation and the review selection.
