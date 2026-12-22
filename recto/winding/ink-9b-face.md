# Does the face selector help off the first PHerc. 9B panel?

On the [first panel](ink-panels.md), selecting a face with [Reader V3](ink-face.md) raised surface AP from 0.49732 to 0.70931, yet reduced ordering within individual CT sections. The association of ink with position there is unusually strong. To test generalization within this scroll, reuse **every one of the 74 Uniform sites** from [OneSheet v0.5.0](ink-9b.md). None overlaps that panel. The previous [Argus, V4 and STOS scores](ink-9b-results.md) are known. This is a new reader comparison on a development set. The decision below precedes the Reader V3 runs here.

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
