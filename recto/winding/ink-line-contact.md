# Which w088 sites are close to another traced sheet?

The [full line test](ink-line172.md) uses all valid w088 positions. A high correlation could include a signal shared with an adjacent winding. [Seatcheck](https://github.com/EconLearn/seatcheck/blob/1a3a3fb2a20b108b1b183956e02ffb345be78504/results/contact_PHerc0172.md#L54-L56) reports this problem on PHerc. 172. We add a separate geometric diagnostic for the 800 × 4,800 strip while prediction is underway, before assembling the score maps. It cannot change the primary outcome.

Use both available neighboring traces, w087 and w089, in the same reconstruction as w088. Form two triangles per complete neighboring quad, splitting from upper left to lower right. Compute Euclidean point-to-triangle distance from each w088 pixel center including triangle edges and vertices. Bounding spheres limit the search. No mesh enters the detector.

| Nearest traced neighbor | 2024 | 2026 |
|---|---:|---:|
| ≤4 voxels | 150,881 | 150,784 |
| >4 to 8 | 209,965 | 210,003 |
| >8 with local support on both traces | 3,028,922 | 3,029,442 |
| No hit within 8 and incomplete local support | 378,232 | 377,771 |
| Total | 3,768,000 | 3,768,000 |
| Subset of >8 with a 12 px interior margin | 2,892,875 | 2,893,328 |

Local support means at least one valid triangle centroid within 48 CT voxels on that trace. Missing or mistaken tracing can still hide a sheet. The counts measure individual pixels relative to triangle meshes. Seatcheck counts ink blobs across the full winding using different sampling.

Reuse the complete field, full validity mask and filters from the [fixed comparison](ink-line172.md#test). Report both depth summaries on both TimeSformer references in each class. To reduce mixing across mask boundaries from the σ 4 px blur, also report the subset whose in-image distance to a nonqualifying pixel exceeds 12 pixels. The wider σ 40 px background can still include neighboring regions. These results test sensitivity to contact. They cannot establish that the same stroke appears only once.

Run this after the full-strip scoring command. Add `--geometry-only` for the counts above without any ink files.

```sh
for i in 0 1
do
    python3 -m recto.winding.ink_line_contact line --scan "$i" --fetch
done
```

[Source and mesh digests](ink_line_contact.py) · [Vesuvius Challenge PHerc. 172](https://scrollprize.org/data_browser/PHerc0172) · [Data and attribution](../../DATA_SOURCES.md). Credit to the scanning, reconstruction and tracing teams and to EconLearn for the adjacent winding analysis. Derived measures CC BY-NC 4.0, original code MIT.
