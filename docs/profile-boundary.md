# Six gaps outside the available scan

**Outcome.** The six-abstention replay below also stopped. Two additional masks returned no M7 signal. The [complete failure analysis](profile-results.md#irregular-masks-on-six-other-scrolls) keeps all 233 placements and reports the eight unsupported ones as ties. Neither protocol passed.

The [original profile test](https://github.com/andreaenea0/scroll-layers/blob/70f00515ed019b9e35510f86c6c020f061a2e7ec/docs/profile-plan.md) requires full coverage. **The primary irregular test failed that requirement.** Its unchanged command stops at the out-of-bounds request on PHerc. 1447. This addendum defines a separate, complete accounting before evaluating the irregular scores with a fallback. The other protocols are unchanged.

The first PHerc. 1447 source segment, `20250502184201-auto_grown_20250502163549332`, contains points beyond the [native M7 extent](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc1447/representations/predictions/surfaces/20250521151220-surface-20260413222639-surface-m7-L0-th0.2.zarr/0/.zarray). The z dimension is 24,297. In the first affected case even the interpolated patch spans z = 24,337.64 to 24,722.28. Six placements request unavailable measurements. At 486 of their 496 hidden vertices the saved reference is itself outside the trilinear sampling domain. This is a limit of the chosen inputs. We cannot infer the cause or the true position of those vertices.

| PHerc. 1447 mask | Hidden | Reference outside | Requested profiles outside | Profiles requested |
| --- | ---: | ---: | ---: | ---: |
| 02-16 | 349 | 349 | 8765 | 8765 |
| 03-07 | 61 | 51 | 1671 | 2133 |
| 00-53 | 51 | 51 | 1765 | 1765 |
| 00-34 | 26 | 26 | 1157 | 1157 |
| 00-36 | 8 | 8 | 765 | 765 |
| 00-07 | 1 | 1 | 289 | 289 |

## Secondary accounting

Run the exact [frozen solver](../scroll_layers/profile_match.py) on the same 233 pairs with no replacements. Whenever any requested profile is outside the acquisition, abstain on that entire mask. No image padding or clipping is allowed. [The secondary scorer](../bench/profile_boundary.py) records the unchanged biharmonic control in **both** columns for the six unsupported masks. They are ties, with identical hashes. Only the remaining 227 cases can support a claim about profile matching. The table above fixes the IDs before comparing errors. An additional missing case stops this analysis. The solver receives no reference values from inside the gap.

```sh
python -m bench.profile_boundary ../cache irregular.csv --fetch
```

[File digests](../bench/profile-files.json) · [Data attribution](../DATA_SOURCES.md)
