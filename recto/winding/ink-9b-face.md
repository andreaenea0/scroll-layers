# Does the face selector help off the first PHerc. 9B panel?

On the [first panel](ink-panels.md), selecting a face with [Reader V3](ink-face.md) raised surface AP from 0.49732 to 0.70931, yet reduced ordering within individual CT sections. The association of ink with position there is unusually strong. To test generalization within this scroll, reuse **every one of the 74 Uniform sites** from [OneSheet v0.5.0](ink-9b.md). None overlaps that panel. The previous [Argus, V4 and STOS scores](ink-9b-results.md) are known. This is a new reader comparison on a development set. The decision below precedes the Reader V3 runs here.

[All 74 sites](ink-9b-face-sites.csv) · [Scores, timings and close pairs](ink-9b-face-results.json) · [Results](#results)

## Decision and scope

Give the same 256³ uint8 crop to Ink Cube with the same frozen Reader V3, once in its ordinary axis-free mode and once with `--face`. Both versions use two reader calls per valid sheet. Hold the [sampling, machine precision and scoring rules](ink-9b.md#fixed-follow-up) fixed. Check all 74 raw crop hashes and all 19,738 low-intensity probe values. There is no global coordinate, mask, orientation, site identifier or known surface in either prediction.

The primary test asks if face selection lifts **mean within-site AP** above ordinary Reader V3 and wins strictly more than 37 of the 74 sites. To claim an improvement over our previous best on this set, also require both conditions against Argus v3 (mean AP 0.47757). Report the per-site metrics, pooled results, all 215 close pairs from seven sites, false hits at 80% recall and positive–positive recovery. Never select one of the two readers using the test labels. Closely related models may agree even when they are wrong. The reference is Reader v2 pseudo-labelling from a public training kit. There is no independent human reading test here.

## Reproduce

Use the [panel environment](ink-panels.md) and [original V3 weights](ink-panels-v3-results.md). Run from the repository root with a fresh results folder. The [runner](ink_9b.py) accepts `--limit` to stop after that many additional sites and resumes using existing predictions.

```sh
python3 -m recto.winding.ink_9b cache sites --fetch --reader-v3 --weights cache/reader-v3.pth
python3 -m recto.winding.ink_9b cache sites --fetch --reader-v3 --weights cache/reader-v3.pth --face
python3 -m recto.winding.ink_9b cache sites --reader-v3 --score > v3.json
python3 -m recto.winding.ink_9b cache sites --reader-v3 --face --score > face.json
```

[Original archive, baselines, terms and credits](ink-9b.md#reproduce). Credit Angelotti et al. and the Vesuvius Challenge teams, Pray Apostel, Domenico Russo, Thomas and Chicoineau, ruiconte and the [Reader V3 contributors](ink-panels-v3-results.md). Code MIT, measurements CC BY-NC 4.0.

## Results

**The improvement on the first 9B panel did not carry over.** The direction selector lost 0.01599 mean AP and won 37 of 74 sites against ordinary Reader V3, below the [required 38 wins](https://github.com/andreaenea0/scroll-layers/blob/e175fed34449283625c469fd5f3c2e2ab868e42f/recto/winding/ink-9b-face.md#decision-and-scope). Argus remains the strongest of the [readers tested here](ink-9b-results.md) on mean AP.

| Method | Mean AP | Mean AUROC | Pooled AP | Pooled AUROC |
|---|---:|---:|---:|---:|
| Reader V3 | 0.43545 | 0.73728 | 0.42793 | 0.82204 |
| Reader V3 with direction | 0.41946 | 0.74216 | 0.41772 | 0.79998 |
| Argus v3 | 0.47757 | 0.75817 | 0.46433 | 0.83783 |

| First vs second, AP | Mean difference | Wins / ties / losses |
|---|---:|---:|
| V3 with direction vs V3 | −0.01599 | 37 / 2 / 35 |
| V3 with direction vs Argus | −0.05811 | 35 / 2 / 37 |
| V3 vs Argus | −0.04212 | 30 / 2 / 42 |

Both methods used the same 131,525 labelled voxels, including 19,177 positives. Both reproduced the 74 raw CT digests of the Argus test and matched the 19,738 low-intensity probe values in the archive. Each used 2,146 two-dimensional reader calls.

**Ranking pairs.** Awarding half a point for ties, ordinary V3 scored 200 of 215 against nearby blanks and 202 against permuted blanks. Direction selection scored 193 in both comparisons. All of its lost points came from `0009B_47_31_33`, where the nearby ordering score was 20/42 against ordinary V3's 31/42. Only seven sites have pairs.

**At 80% pooled recall**, both methods kept 15,342 positives. Choosing the cutoff on the same scores allows the number of nearby blanks above threshold to decrease even as the positive–blank ordering gets worse.

| Method | Cutoff | Hits on 112,348 blanks | Nearby blanks hit / 215 | Both positive hits / 37 | Hits on low-intensity probes A / B |
|---|---:|---:|---:|---:|---:|
| Reader V3 | 0.279948 | 33,744 | 42 | 30 | 6,783 / 3,533 |
| Reader V3 with direction | 0.284339 | 35,504 | 13 | 31 | 6,649 / 3,484 |

[See the other methods on these probes](ink-9b-results.md#at-80-pooled-recall). The probes record CT intensity. They cannot establish where an annotation belongs.
