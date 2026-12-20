# Can native CT improve a fine-grid hole fill?

This plan fixes the solver, code, cohort and tests before computing the two new score tables. The scans and ATLAS are public. We used the two ScrollJoin recovery groups to design the method and inspected the availability and dimensions of the new inputs. Some of these scans and surfaces have also appeared in our tracing work. Separation here means disjoint padded windows within this experiment. We make no claim of a blind challenge or of independent ground truth.

## Reference and solver

[ScrollJoin's recovery study](https://github.com/MuhittinYilmazer/ScrollJoin/blob/fc725e93de139fb901fdd63265b28c8f585b3091/experiments/holes/recovery.md) compares Villa, harmonic and biharmonic interpolation. We reproduced its strongest median XYZ baseline on both scans. We concealed the same center, reconstructed it with a fixed-rim least squares Laplacian and matched **360 of 360** published non-timing values (40 crops × 9 metrics) at the dated revision. We did not rerun Villa. The 40 crops are development data. On them the proposed fill reduced XYZ RMSE on 34, reduced CT rendering error on 33 and reduced worst pitch error on all 40. Points beyond six voxels rose from 70 to 75. This last result matters because a small average error can conceal a jump between sheets.

[Our solver](../scroll_layers/dense.py) estimates offsets from a profile in the native volume along each interpolated normal. It searches within six voxels, penalizes distance, interpolates the peak and regularizes offsets across the gap. It then evens out arc lengths along horizontal and vertical runs bounded by known points. It never uses ATLAS coordinates inside the mask. No model is trained. All methods receive the same surviving XYZ. Each method returns all masked vertices and must preserve every supplied coordinate.

| Name | Operation |
| --- | --- |
| plate | Minimize the sum of squared discrete Laplacians in XYZ, including known centers adjacent to the gap |
| arc | Plate followed by redistribution only |
| ct | Plate followed by profile fitting only |
| joint | Plate followed by both steps, in the order above. **Primary method** |

## Frozen samples

The [selector](../bench/dense_cases.py) reads all 18 pinned [ATLAS-15k shards](https://huggingface.co/datasets/Qualzz20/ATLAS-15k/tree/fabd0c5496d5584a5f4c5783ee60d471198e182f), only using meshes flagged `3DINK_PRIZE_ALLOWED`. A valid center crop must be complete. Its outermost rim determines the CT box, rounded outwards with a 24-voxel margin. Boxes exceeding 48 million voxels or extending below zero are excluded. Data access uses the native public Zarr level 0. No box may intersect a previously selected box on that scroll, including the 40 development boxes. We select small before large, in ascending order of the first 20 hex characters of SHA-256 of `SL/repair/{side}/{id}` within each scroll.

| Test | Tile | Erased center | Cap per scroll | Scrolls | Crops | Erased vertices |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Primary | 55 × 55 | 33 × 33 | 20 | 28 | 501 | 545,589 |
| Larger gaps, reported separately | 107 × 107 | 77 × 77 | 6 | 22 | 126 | 747,054 |

Manifests are compact JSON with sorted keys and a trailing newline. The CLI checks these SHA-256 values before scoring.

```text
55   48a18a969b0f27da23bdc1224e819e990036932e8bda30539448d995074b2053
107  50b00f867a81fd42189a1e72b7f7c914d0b5dae4750ccd4e61bb2fee46cff184
```

## Decision and reporting

The primary comparison is **joint vs plate on small gaps**. Compute XYZ RMSE in native voxels for each crop, average the crop values within each scroll, then weight all scrolls equally. A win requires a lower overall value and lower scroll means on more than half of the 28 scrolls. A tie is never a win. We will report the same comparison on larger gaps regardless of the outcome. We will publish losses, failures and the two intermediate variants. The code stops on missing observations, nonfinite results or any modification of known vertices. No failing case may be replaced or dropped.

Additional measurements use only erased vertices or grid edges touching them. CT rendering error is the mean absolute difference in native uint8 intensity at corresponding UV positions at offsets −2, 0 and +2 along each surface's own unit normal. It measures the reproducibility of sampling. The CT-aware method uses that same scan during fitting. Other metrics are the 95th percentile and maximum of XYZ distance, median absolute projection of displacement on the reference normal, counts beyond six voxels and of nonpositive normal dot products, mean absolute edge-length error and the maximum absolute relative edge-length deviation from the median reference pitch. Report the two counts as totals too. For examples choose the largest paired gain, closest to the median paired change and largest paired loss per size, resolving ties by scroll and crop identifier.

This experiment tests bounded gaps at approximately two-voxel pitch. It does not validate coarse exported meshes, open tears, a particular winding identity or recovery of writing.

## Replay

From the repository root with Python 3.10+ and a C++17 compiler, use a cache outside the checkout. The development run needs one parquet shard plus CT. The two new tests need about 8.6 GB of parquet data plus many GB of native CT blocks. Already cached inputs are reused. Omit `--fetch` for offline use. The output filenames must be new.

```sh
python -m pip install -e '.[benchmark,zarr]'
python -m bench.dense ../cache development development.csv --fetch
python -m bench.dense ../cache small small.csv --fetch
python -m bench.dense ../cache large large.csv --fetch
```

Use `--plan-only` to verify selection without fetching CT, or `--crop 001bb0cf9a65fa3551a3` on development to score only the first PHerc0841 case. [Scoring code](../bench/dense.py) · [Data and attribution](../DATA_SOURCES.md).
