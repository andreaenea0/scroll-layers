# Disk after the fine-scan annotation update

**49 of 104 windows remain when we remove all four files changed upstream.** On these windows, average precision with missed ink given zero credit is **51.07% for Disk versus 39.02% for Seed Surface**. The fraction within two voxels on the starting stroke is 50.54% versus 43.23%. Longer errors increase too.

[HercuLabels release 2026.12.21.17](https://github.com/dreamskid/herculabels/commit/051174c4b1c7f9b4cf33deff6b9d87c002763bdc) places the labels on the plain fine mesh. Its author reports a displacement of about 0.1 mm within the plane of the right sheet in the preceding version. The four previous SHA-256 values below match the files [pinned for Disk](strokes.py). A tenth of a millimeter is large compared with a native voxel here. It can affect the seed, which points qualify and how the ink map lines up with them.

| Canvas index | Scan and annotation | Old SHA-256 prefix | New prefix |
|---:|---|---|---|
| 0 | PHerc. 500P2, 20250825181859 | d364e6d0d397 | b7ece952e2ef |
| 1 | PHerc. 841, 20260220213127 | eba557a1f727 | 14401eeca4e7 |
| 2 | PHerc. 841, 20260220214732 | 2a66a2bc77ea | fbd2eac6d073 |
| 3 | PHerc. 841, 20260221022814 | 8524032f4cd3 | 4b23a12e6655 |

The remaining windows come from PHerc. 814 (5), 139 (2) and 1447 (42). This post-hoc check uses the two published tables only. We have **not** rerun inference with replacement labels. Keep the original aggregate attached to its original files. In particular, the “5 of 5” direction on the previous references cannot establish the same result on the revised ones.

## Reader V4

[Original 104-window comparison](disk-reader-results.md) · [Window measurements](disk-reader.csv). The mean weights each window equally. The last column counts mesh hits more than eight and up to 24 voxels away across the entire query set, including blank locations.

| Reference group | Windows | Positions | Seed Surface | Disk | Wins / ties / losses for Disk | Distant hits, Seed / Disk |
|---|---:|---:|---:|---:|---:|---:|
| Original | 104 | 48,466 | 38.19% | 50.28% | 70 / 3 / 31 | 283 / 1,518 |
| Files since replaced | 55 | 28,095 | 37.44% | 49.58% | 40 / 2 / 13 | 281 / 984 |
| Other files | 49 | 20,371 | 39.02% | 51.07% | 30 / 1 / 18 | 2 / 534 |

On the 49 windows Disk supplies predictions on 3,070 of 3,137 labelled positives versus 2,240 for Seed Surface. As in the original comparison, coverage drives much of the result. Counting missing predictions tied last gives 51.74% versus 43.91%.

## Geometry on each positive stroke

[Original geometry comparison](strokes-results.md) · [Per-stroke counts](strokes.csv). These are positions on the stroke alone. Each stroke contributes its own fraction within two voxels. The reader test above also samples other labelled locations around the seed.

| Reference group | Strokes | Positions | Seed Surface | Disk | Distant hits, Seed / Disk |
|---|---:|---:|---:|---:|---:|
| Original | 104 | 8,045 | 42.68% | 55.35% | 70 / 339 |
| Files since replaced | 55 | 5,323 | 42.20% | 59.63% | 70 / 248 |
| Other files | 49 | 2,722 | 43.23% | 50.54% | 0 / 91 |

## Reproduce the exclusion

From the repository root, using only the two public CSVs:

```sh
python3 - <<'PY'
import csv
from statistics import mean

for file in ("disk-reader", "strokes"):
    with open(f"recto/winding/{file}.csv", newline="") as f:
        rows = [r for r in csv.DictReader(f) if int(r["canvas"]) >= 4]
    assert len(rows) == 49
    for m in ("seed", "disk"):
        if file == "disk-reader":
            score = mean(float(r[m+"_ap_seen"]) for r in rows)
            distant = sum(int(r[m+"_above8"]) for r in rows)
        else:
            score = mean(int(r[m+"_within2"])/int(r["points"]) for r in rows)
            distant = sum(int(r[m+"_over8"]) for r in rows)
        print(file, m, f"{score:.2%}", distant)
PY
```

[Credits and original data terms](strokes-plan.md#sources). This change concerns the named 3D annotation files. The [HTC682 comparisons](ink-panels-results.md) use the external author's [registered high-resolution panels](https://github.com/HTC682/ink-in-3d/blob/e6c80d47f83d19d056ad8aad7da31a146c3afa03/SOURCES.md#how-evaluation-locations-were-chosen). [Ink depth](ink-depth.md) constructs its queries from the official masks and meshes and checks them against an external benchmark. They do not consume these four files. Their own registration limitations still apply.
