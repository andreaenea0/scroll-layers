# Geometric reach at 104 existing ink strokes

[HercuLabels corrected four input files](https://github.com/dreamskid/herculabels/commit/051174c4b1c7f9b4cf33deff6b9d87c002763bdc) after this run. They affect 55 of 104 windows. The [49-window sensitivity analysis](disk-revision.md) excludes those files.

[Fixed plan before scoring](https://github.com/andreaenea0/scroll-layers/blob/b671b7a1714e1d4e1dbdc1a5c423058fef9896f7/recto/winding/strokes-plan.md) · [Every stroke](strokes.csv) · [Reproduce](strokes-plan.md#run) · [Run the tool](disk.md) · [Original annotations and terms](strokes-plan.md#sources)

Starting from one nearby point on unmarked papyrus, **Scroll Layers Disk reached 55.35% of the annotated positions within two voxels per stroke, versus 42.68% for Vesuvius Seed Surface**. The pre-specified difference is 12.66 percentage points before rounding. Each positive stroke counts equally. The improvement held in both groups, with a large increase in hits far from the reference as well.

This is a geometry test at known ink coordinates. Both tracers received the same public M7 cube, seed and initial axes. The seed came from a non-ink annotation approximately 80 voxels from the stroke center. The solvers received no other marks. Only at scoring did we intersect the masked triangles along annotated surface normals. A missing intersection is a failure at every tolerance. We do not infer whether the letters are readable.

## All eight canvases

| Scroll | Strokes | Points | Seed Surface | Disk | Wins / ties / losses |
|---|---:|---:|---:|---:|---:|
| PHerc0500P2 | 19 | 2,883 | 47.18% | 57.05% | 13 / 4 / 2 |
| PHerc0841 | 36 | 2,440 | 39.57% | 60.99% | 20 / 9 / 7 |
| PHerc0814 | 5 | 251 | 51.24% | 54.87% | 2 / 3 / 0 |
| PHerc0139 | 2 | 126 | 44.09% | 41.94% | 0 / 1 / 1 |
| PHerc1447 | 42 | 2,345 | 42.23% | 50.43% | 19 / 14 / 9 |
| **Combined** | **104** | **8,045** | **42.68%** | **55.35%** | **54 / 31 / 19** |

The six validation canvases transferred from higher-resolution scans give 42.99% → 58.68% over 62 strokes. The two PHerc. 1447 canvases with hand annotations give 42.23% → 50.43% over 42. PHerc. 139 has only two groups and goes slightly down. The local windows are correlated. Registration error and artifacts of the original annotation surfaces are possible.

## Where the gain comes from

| Pooled point counts | Seed Surface | Disk |
|---|---:|---:|
| Intersection within ±24 voxels | 5,563 | 7,775 |
| Within 1 voxel | 2,313 | 2,682 |
| Within 2 | 3,867 | 4,668 |
| Within 4 | 5,035 | 6,477 |
| Within 8 | 5,493 | 7,436 |
| Over 8 through 24 | 70 | 339 |
| Missed or farther than 24 | 2,482 | 270 |

On the 5,522 positions where both yield a hit, Disk has 3,907 within two voxels versus 3,867. The other 761 of 801 additional close hits come from having a surface in more places. These results favor inspection coverage. The increase from 70 to 339 large offsets makes automatic acceptance risky.

**Examples of failures.** On canvas 4, stroke 2 (PHerc. 814), Disk has all 46 points over eight voxels away, while the other estimator has no intersections. On canvas 0, stroke 14 (PHerc. 500P2), neither recovers any of 158 positions within two. In the [per-stroke CSV](strokes.csv), canvases follow the order of the file list and stroke indices follow sorted scribble IDs. The last column per method restricts two-voxel successes to the common intersections.

The seed study and the stroke study use different reference points and evaluation directions. A single projected graph cannot represent every fold. On the [earlier five-scroll comparison](disk.md#test-on-the-other-30-one-point-locations), the direction was the seed normal and the masks were checked by bilinear interpolation. This study measures actual triangle intersections along local reference normals. The annotation data and scores are subject to [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/).
