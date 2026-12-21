# Reader V4 on a chart grown from M7 alone

[Plan fixed before scoring](https://github.com/andreaenea0/scroll-layers/blob/77a6bf731fe7c3ec1a1fec765228d5186247c09a/recto/winding/chart-reader-plan.md) · [Code](chart_reader.py) · [All 30 cases](chart-reader.json) · [Setup and replay](chart-reader-plan.md#run)

**The chart passed the planned signal test in the regions it reached.** At the 15 accepted landmarks on PHerc. 139 the fixed reader achieved **60.91% mean average precision** (AP) on the reconstructed face, compared with **41.13%** and **42.15%** on the two displaced stacks. It beat the inward control in 15 of 15 regions and the outward control in 14 of 15. The other 15 of 30 landmarks had no chart vertex within the specified four-voxel tolerance and were declined before inference.

We used one known 3D location per window to choose the turn for this test. Growth itself used the public M7 field, a fixed axis and a starting height. There were no input meshes or ink labels in the growth step. We used the known meshes to locate and score the test regions. These are familiar public annotations, potentially seen in Reader V4 training. No new text is claimed.

| Offset along normal | Mean AP | Mean AUROC | Supported pixels |
|---|---:|---:|---:|
| −12 voxels | 41.13% | 44.15% | 1,018,080 |
| Chart | 60.91% | 58.97% | 1,018,080 |
| +12 voxels | 42.15% | 43.84% | 1,018,080 |

Means weight each region equally. Of **1,221,192** labeled pixels in accepted regions, **515,212** are marked as ink. All labels project within the frame. They map to 1,095,948 distinct output pixels summed over the windows. The score includes all 203,112 unsupported pixels at the bottom of the ranking, tied with each other. Missing coverage can dominate the result, particularly when the missing region contains disproportionately many positive labels. A low AUROC on a displaced stack does not by itself establish an inverted signal.

## AP by region

| Case | Winding | Supported / labeled | −12 | Chart | +12 |
|---:|---|---:|---:|---:|---:|
| 6 | w039 | 91,227 / 102,063 | 34.38 | 74.42 | 40.93 |
| 7 | w039 | 102,271 / 102,271 | 48.06 | 61.72 | 43.51 |
| 8 | w039 | 57,901 / 85,807 | 38.86 | 59.60 | 42.60 |
| 9 | w039 | 39,266 / 53,799 | 38.55 | 59.74 | 54.39 |
| 11 | w040 | 102,400 / 102,400 | 56.75 | 60.09 | 33.09 |
| 12 | w040 | 19,412 / 94,052 | 47.54 | 48.65 | 51.54 |
| 14 | w040 | 82,609 / 83,822 | 39.65 | 52.90 | 40.07 |
| 15 | w040 | 82,989 / 83,274 | 49.22 | 68.26 | 42.09 |
| 17 | w041 | 97,200 / 102,087 | 38.65 | 59.23 | 46.39 |
| 19 | w044 | 91,937 / 100,708 | 34.81 | 77.37 | 40.97 |
| 20 | w044 | 55,588 / 99,277 | 33.16 | 47.19 | 32.72 |
| 22 | w044 | 72,049 / 72,049 | 38.90 | 82.91 | 43.09 |
| 23 | w044 | 51,270 / 51,270 | 29.41 | 62.50 | 35.32 |
| 26 | w040 | 56,607 / 57,146 | 56.01 | 66.06 | 52.57 |
| 29 | w040 | 15,354 / 31,167 | 33.01 | 33.03 | 33.00 |

Case 12 loses to the outward shift and only covers 19,412 of 94,052 labels. Case 29 wins by less than 0.04 percentage point against either control, near its ink prevalence of 33.36%. Counts for these cases remain in the main test. Cases 0, 1, 2, 3, 4, 5, 10, 13, 16, 18, 21, 24, 25, 27, 28 were declined. This includes all six locations on w035.

## When two neighboring meshes are available

The [earlier reconstruction between known neighbors](../stack/layer-results.md) accepted 27 of 30 regions. On the 14 common regions its fitted M7 estimate scored **79.50%** versus **61.03%** here. The present chart also supplies case 17 on w041, declined by the other method, at 59.23%. The geometry, orientation, mapping from the labels and spatial support differ between these trials. Where the neighbors are available the earlier method remains a useful first choice. The chart allows the same reader to be tested without those guides.

The [released procedure](chart-reader-plan.md) uses Reader V4 with the weights and label paths in the [data manifest](../reading-plan.json). We ran the same evaluation in separate regions using cached plane 14 of the two label arrays. The supervision and ink totals agree with the previous experiment at every accepted site. [Data credits](../../DATA_SOURCES.md)

## Repeatability

The [pre-scoring field](chart-reader-plan.md) contains 86,141,981 vertices. Growing all 68 slabs again with the released CPU command produced 86,141,985 vertices. Exactly 24 entries of the binary mask differ at Z 7988–8036. All shared radii agree. We have not isolated the cause of the differences. Both fields cover 306.54 cm² as rounded to two decimals.

The comparison uses the originally specified field. In the replay, every landmark distance, chosen column, sampling mask, supported XYZ position and normal agrees bit for bit with that field. All 15 test windows lie below the changed slab in Z coordinates. The [current loader](chart_reader.py) recognizes both digests. The [test as originally published](https://github.com/andreaenea0/scroll-layers/blob/77a6bf731fe7c3ec1a1fec765228d5186247c09a/recto/winding/chart_reader.py) recognizes only the first. To check the common inputs, run this from the repository root with the reference meshes in `public-bucket`.

```python
import hashlib
import json
from pathlib import Path
import numpy as np
from recto.winding import chart_reader as cr

chart = cr.load(Path("extended/chart.npz"))
digest = hashlib.sha256()
for site in cr.SITES:
    index, turn, y, x, _, _ = site
    mesh = cr.PLAN["scans"][f"w{turn:03d}"]["mesh"]
    ref = cr.read_xyz(Path("public-bucket") / mesh)
    center = cr.label_points(ref, np.array([y]), np.array([x]))[0]
    dist, col = cr.locate(chart, center)
    digest.update(json.dumps([index, dist, col]).encode())
    if dist is None or dist > 4:
        continue
    pts, normals, mask = cr.xy_frame(chart, center, col)
    for arr in (mask, pts[mask], normals[mask]):
        digest.update(arr.tobytes())
print(digest.hexdigest())
```

With the same floating-point implementation the combined SHA-256 was `739e2e2dd39bb4bb6676dc3dd9caf3ef36a0b18736b4b0cfd0330774691f0a86` in both runs.
