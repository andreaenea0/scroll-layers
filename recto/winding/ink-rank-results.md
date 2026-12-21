# Choosing between two labelled windings on PHerc. 1447

**The original Ink Cube remains the default.** Ranking the scores within each estimated sheet helped with short-range changes of side. It also lost absolute evidence. It met both conditions on the [preselected subset](https://github.com/andreaenea0/scroll-layers/blob/92096430ca306ffb2939c592f0db20f8db6f8389/recto/winding/ink-rank.md#confirmation-plan-fixed-before-scoring-rank-on-these-locations), with a gain of only 0.45 percentage points in balanced choice. On the full confirmation set, balanced choice fell by 1.33 points and false hits on paired blanks increased.

[Every tile and distance bin](ink-rank.csv) · [Prediction and scoring commands](ink-rank.md#reproduction) · [Original pairing and tie rules](ink-pairs.md#scoring) · [External Duet benchmark](ink-duet.md)

## Read the columns

Each column in the scan has two separately annotated endpoints on w058 and w060. For the choice test exactly one must carry an ink label. w058 and w060 below give the fraction of correct choices when that winding is the positive one. Balanced is their unweighted mean. A switch links two nearby columns with opposite answers, with no reuse. Both decisions must be strictly correct. Contrast order asks only whether the score difference moves in the correct direction. Blank error is the fraction of paired blanks called positive at 80% recall on the mixed pairs. Lower is better for that column. The band takes the maximum of seven samples within ±28 μm.

## Primary confirmation on 25 new crop origins

These 2,257 columns include 763 with ink only on w058 and 433 with ink only on w060. Use the center scores of Original and Rank for the two fixed conditions.

| Score | Field | w058 | w060 | Balanced | Both right on a switch | Contrast order | Blank error |
|---|---|---:|---:|---:|---:|---:|---:|
| Center | Original | 82.70% | 66.74% | 74.72% | 158 / 209 | 93.30% | 57.36% |
| Center | Rank | 76.67% | 73.67% | 75.17% | 177 / 209 | 98.56% | 56.77% |
| Center | 70/30 | 77.72% | 71.13% | 74.43% | 171 / 209 | 99.04% | 56.19% |
| Band | Original | 81.52% | 82.45% | 81.98% | 159 / 209 | 92.82% | 48.24% |
| Band | Rank | 70.64% | 84.53% | 77.58% | 161 / 209 | 96.65% | 51.09% |
| Band | 70/30 | 73.53% | 84.06% | 78.80% | 168 / 209 | 97.13% | 50.17% |

Rank got both choices right 19 more times on 209 switches. Its pooled single-choice accuracy **fell** from 76.92% to 75.59%. It improved the underrepresented direction while losing on the more frequent w058 side. The band result also went down.

## All 50 confirmation crop origins

All 4,422 complementary columns, including the primary subset, give 1,219 w058-only and 1,358 w060-only positives. At least one endpoint is in a tile used earlier for the 40,000-point test. Switches are matched again within this population.

| Score | Field | w058 | w060 | Balanced | Both right on a switch | Contrast order | Blank error |
|---|---|---:|---:|---:|---:|---:|---:|
| Center | Original | 87.20% | 80.04% | 83.62% | 297 / 455 | 89.01% | 23.44% |
| Center | Rank | 81.38% | 83.21% | 82.29% | 325 / 455 | 89.01% | 35.51% |
| Center | 70/30 | 83.18% | 82.99% | 83.09% | 322 / 455 | 90.11% | 33.84% |
| Band | Original | 85.97% | 85.64% | 85.81% | 302 / 455 | 86.37% | 24.64% |
| Band | Rank | 75.47% | 88.44% | 81.96% | 303 / 455 | 81.54% | 40.01% |
| Band | 70/30 | 78.67% | 88.07% | 83.37% | 312 / 455 | 83.74% | 36.20% |

## First run on 62 crops

All 11,546 initial columns excluded those tiles at both endpoints. 1,143 have ink only on w058 and 2,009 only on w060. The original prediction and [test](https://github.com/andreaenea0/scroll-layers/blob/1170241b3c4112226617999592e5c3e58a9a04fb/recto/winding/ink-pairs.md) were fixed first. This became the development set for Rank. We tried [16 alternatives](ink-rank.md#method-and-development-results) after examining the original results.

| Score | Field | w058 | w060 | Balanced | Both right on a switch | Contrast order | Blank error |
|---|---|---:|---:|---:|---:|---:|---:|
| Center | Original | 95.63% | 51.62% | 73.62% | 90 / 560 | 91.43% | 53.90% |
| Center | Bridge | 91.78% | 42.31% | 67.04% | 132 / 560 | 75.54% | 75.67% |
| Center | Rank | 87.58% | 68.19% | 77.88% | 311 / 560 | 89.82% | 51.46% |
| Center | 70/30 | 90.73% | 64.01% | 77.37% | 245 / 560 | 92.14% | 51.68% |
| Band | Original | 95.63% | 51.57% | 73.60% | 80 / 560 | 91.96% | 54.22% |
| Band | Bridge | 97.38% | 43.65% | 70.51% | 60 / 560 | 85.54% | 72.11% |
| Band | Rank | 82.59% | 70.93% | 76.76% | 344 / 560 | 87.50% | 54.47% |
| Band | 70/30 | 90.81% | 66.05% | 78.43% | 287 / 560 | 92.68% | 53.68% |

### Matched comparison with Bridge

We also ran [ericnyt's Bridge on the same inputs](https://github.com/andreaenea0/scroll-layers/blob/6a7a9dad329374eacbc8972ecfc7b75193bdca5a/recto/winding/ink-pairs.md#matched-bridge-run). The comparison covered all 62 crops, 161,644 queries and 4,609 Bridge reader calls. Both pipelines used the same frozen Argus v3 reader, umbilicus, CPU precision, query grid and blending. Their geometry and intensity processing differ. The relevant comparison here is with **Original**. We developed Rank on these same columns.

- Original increased balanced center accuracy from 67.04% to 73.62%. With the band maximum, accuracy rose from 70.51% to 73.60%. At 80% recall the center blank-partner error fell from 75.67% to 53.90%, still high.
- Bridge won the stricter center test on pairs where the ink-bearing winding changes. It got both decisions right on 132 of 560 switches, versus 90 for Original. For the band, the counts were 60 and 80, respectively. Bridge also had higher band accuracy when w058 alone carried ink.
- We only ran this comparison on the initial population. Bridge materialized all voxels while Original skipped unused levels. We make no speed claim from this run.

## What limits this test

- **New origins can still share input voxels** with a development crop. Forbidding all overlap leaves 419 mismatches in a single direction and no switches. The two measured directions occur together in only two w058 tiles per selection.
- Consecutive positive pixels can belong to one stroke. A difference of 19 successes does not imply 19 independent findings. The reference masks can have omissions. The test also cannot tell how many unlabelled surfaces lie in between.
- The [CSV](ink-rank.csv) counts 00, 01, 10 and 11 in w058, w060 order. Distance bins are lower-inclusive and upper-exclusive in native voxels. Tile keys give w058 row and column at the top left. Empty metrics lack the corresponding class or apply only to the whole selection.

[Data sources and terms](../../DATA_SOURCES.md#ink-from-raw-ct-crops)
