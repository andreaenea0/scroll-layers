# Do transferred ink marks score higher in the native CT?

[Ink Transfer](https://github.com/Mickey123123/vesuvius-ink-transfer/blob/2a5d8141c4e541e4b05d287190d311e8a04495d9/README.md) provides fine-scan STOS seed paths moved onto four independent native acquisitions. This is a chance to check [Ink Cube](ink-cube.md) on annotations that were placed **in a different scan**. The registration is based on local CT texture and can be wrong. Some of these scrolls and nearby tissue occur in other experiments. This test makes no claim that the pretrained model has never seen the tissue.

## Decision set before inference

Use all **854** distinct non-grown seed IDs. Score each sampled point of the center path directly from the native 3D field. The average within each ID is one score. Rank positive IDs against negative IDs in that scroll by AUROC with half credit for ties. Give each scroll the same weight. Compare to the [published registered-to-registered probe](https://github.com/Mickey123123/vesuvius-ink-transfer/blob/2a5d8141c4e541e4b05d287190d311e8a04495d9/validation/probe_results.json). Count an improvement only if the mean exceeds **0.707572**, at least three scrolls improve, **and PHerc. 139 improves**. The three smaller sets have just 19 positive IDs between them.

| PHerc. | IDs | Ink IDs | Points | Cubes | Published probe AUROC |
|---|---:|---:|---:|---:|---:|
| 9B | 14 | 5 | 536 | 16 | 0.77778 |
| 139 | 795 | 111 | 29,085 | 307 | 0.56063 |
| 500P2 | 10 | 3 | 400 | 9 | 0.90476 |
| 814 | 35 | 11 | 1,388 | 27 | 0.58712 |

The [probe](https://github.com/Mickey123123/vesuvius-ink-transfer/blob/2a5d8141c4e541e4b05d287190d311e8a04495d9/probe.py) is a small regularized classifier with cross-scroll training. We reuse the author's seed transfers and sampling rule. The original annotations, any registration errors and the three smaller sample sizes all matter. The probe holds out each scroll during fitting and uses local descriptors. Ink Cube uses Domenico Russo's public [Reader V3](ink-depth-v3.md) checkpoint on much wider areas with no training here. We have already seen our Reader V3 results on other tests. We cannot exclude an advantage from past exposure.

## Fixed field and queries

Read the four [Parquet files](https://github.com/Mickey123123/vesuvius-ink-transfer/blob/2a5d8141c4e541e4b05d287190d311e8a04495d9/examples/seeds/manifest.json) in the released order. For each scroll reset the NumPy default generator to 7460, sort unique IDs and take up to 40 points per ID without replacement, pooling all of its paths first. The [adapter](ink_seeds.py) verifies both the Parquet SHA-256 and a SHA-256 over the ordered little-endian float32 ZYX sample. We reproduce the selection from the native released tables. We cannot verify it against an independent ordered query hash from the author.

Every native coordinate belongs to one fixed origin-aligned 192³ cell. Give that cell a 32-voxel border from the same raw CT. The standard axis-free reader sees only the resulting 256³ uint8 crop. Trilinearly sample its float predictions at the fractional native position. Query access can skip unused calculations. It cannot change the prediction at a voxel. There is no mesh, fine scan, transfer field, mark label, ID, or reader direction hint inside the detector.

Also compute a local unit normal from the gradient of the CT depth field. Compare the peak and mean at offsets −4 through +4, the peaks in the same windows shifted by ±13, and peak raw CT intensity at −4 through +4. The sign of this normal is local. These controls can measure displacement sensitivity, but another sheet could carry ink. Keep the primary center result regardless of their scores.

## Reproduce

Follow the [CPU setup](ink-cube.md#quick-check-on-pherc-841) and install `pyarrow`. Allow tens of GB for the optional disk cache or use a bounded cache with the same reader. No GPU is required. Add `--only PHerc0814` etc. to process or score one scroll.

```sh
python3 -m recto.winding.ink_seeds cache seed-run --weights cache/reader-v3.pth --fetch
python3 -m recto.winding.ink_seeds cache seed-run --collect
```

All inputs stay on their original hosts. Credit [Mickey123123](https://github.com/Mickey123123/vesuvius-ink-transfer/blob/2a5d8141c4e541e4b05d287190d311e8a04495d9/NOTICE.md), Angelotti et al., the Vesuvius Challenge and STOS annotation team, and Domenico Russo. We sampled and scored transferred coordinates. No new reading is claimed. [Data terms](../../DATA_SOURCES.md), measurements CC BY-NC 4.0, original code MIT.
