# Four marks in 19 more regions of Scroll 1

**Moving the tracing window helped in every region.** At 26–64 voxels from the guide, a single wide prediction landed on another labelled sheet 61,124 times. Relay did so 25,025 times (−59.1%) and gained 36,461 hits on the requested sheet. Both methods used the same four marks and the same Spatial v5 model.

**Where to inspect first?** Taking the first 238 of 1,192 Relay traces by our review score includes **20,634 of 30,881** hits on other sheets across the full width (66.8%). Sorting by the largest depth step includes 13,260 (42.9%). A competing sheet can attract a tracing window and then stay with it for many smooth rows. Overlapping windows let us look for where their predictions began to disagree.

[Protocol and code fixed before the 19-region run](https://github.com/andreaenea0/scroll-layers/blob/f1154c7413b920ccf3801bffb497d554c90ce063/recto/winding/relay-check.md) · [Get the trace and review point](relay-check.md) · [All region counts](relay-check.csv) · [First 13 regions](relay-results.md)

## Which traces to inspect

Each trace gets a rank and one suggested location. We pooled the 1,192 traces from all 19 regions and ranked them once. In total 388 contained at least one eligible hit on a different nonzero ID. The two controls see the identical Relay surface. **Step** uses the largest jump in predicted depth. **Neighbor** uses the largest local Spatial v5 probability of foreign material at the chosen depth. **Review** combines local competition with disagreements between overlapping windows and carries risk along the trace.

| Rank the first 238 by | Traces with another ID | Hits on another ID | Average precision over all ranks |
|---|---:|---:|---:|
| Step | 124 | 13,260 | 0.5025 |
| Neighbor | 133 | 13,173 | 0.5085 |
| Review | **155** | **20,634** | **0.6315** |

Both required counts rose. The review queue still misses **233** affected traces. Its top 238 contain 83 traces without an observed hit on another ID. The instance mask is incomplete. A trace that leaves the target and lands in unlabelled CT can also require repair.

As an additional check, ranking separately within each region at a rounded 20% budget gives more affected traces than Step in 13 regions, ties in four and fewer in two. Hits found rise in 14, tie in two and fall in three. The `local_` columns of the CSV use these per-region budgets. Summing them does not reproduce the global ranking.

### Can one marker find a problem?

Counts give the number of suggested points that are on or near **any** eligible hit on another ID in the same trace. Grid distances use Euclidean row and column differences at two-voxel pitch. The final column measures straight-line distance in the original 3D scan.

| Traces checked | Marker | Exact | Within 4 grid steps | Within 8 grid steps | Within 8 voxels in 3D |
|---|---|---:|---:|---:|---:|
| First 238 | Step | 13 | 57 | 70 | 26 |
| First 238 | Neighbor | 17 | 45 | 59 | 32 |
| First 238 | Review | 35 | 85 | 101 | 52 |
| All 1,192 | Step | 43 | 180 | 221 | 95 |
| All 1,192 | Neighbor | 50 | 151 | 193 | 102 |
| All 1,192 | Review | 81 | 198 | 231 | 130 |

Only **52 of the 155** affected traces in the Review queue have a marker within eight 3D voxels of an observed error. Inspect the surrounding trace back toward the guide. The orange point alone cannot decide which layer to keep.

### If the budget is individual vertices

All 2,199,232 unmarked positions compete, including positions outside the scoring mask. Review here ranks by propagated risk without the extra incident-step weight used for its one suggested marker. No points were removed or corrected. The five-percent selection captures 40.1% of all labelled hits on other sheets, but also contains 60,095 target hits.

| Budget | Rank by | Inspected | Eligible | On another ID | On target |
|---|---|---:|---:|---:|---:|
| 1% | Step | 21,992 | 14,228 | 1,202 | 8,437 |
| 1% | Neighbor | 21,992 | 16,281 | 1,902 | 11,189 |
| 1% | Review | 21,992 | 12,512 | 2,657 | 7,354 |
| 5% | Step | 109,962 | 86,276 | 4,592 | 64,773 |
| 5% | Neighbor | 109,962 | 93,145 | 8,119 | 68,224 |
| 5% | Review | 109,962 | 86,416 | 12,381 | 60,095 |
| 10% | Step | 219,923 | 181,669 | 8,377 | 144,228 |
| 10% | Neighbor | 219,923 | 193,534 | 13,434 | 151,119 |
| 10% | Review | 219,923 | 187,574 | 18,239 | 144,516 |

## Does the longer trace transfer?

The upstream validation set supplies all 19 regions at eight Z origins outside the elevation of our first 13-region test. The original v5 short-range counts match the author's published counts in every region. We had seen these counts. The upstream author used these regions for model selection. We developed our review method on other regions, including the first 13. The checks here test transfer of the extension and the marker on **one scroll**.

| Reach from the guide | Method | Eligible | Target | Other ID | Unlabelled | Outside | Traces with another ID |
|---|---|---:|---:|---:|---:|---:|---:|
| 2–24 | Original v5 | 799,812 | 775,608 | 4,564 | 19,640 | 0 | 163 |
| 26–64 | Wide v5 | 1,297,161 | 1,181,570 | 61,124 | 54,467 | 0 | 621 |
| 26–64 | Relay | 1,297,161 | 1,218,031 | 25,025 | 54,062 | 43 | 344 |
| 2–64 | Wide v5 | 2,100,512 | 1,939,636 | 84,654 | 76,222 | 0 | 673 |
| 2–64 | Relay | 2,100,512 | 1,994,511 | 30,881 | 75,077 | 43 | 388 |

Target coverage in the outer band increases from **91.09% to 93.90%**. The target count rises and the other-ID count falls for both the outer and full bands in **19/19** regions. Guide samples are excluded. Wide and Relay share all rays and eligibility masks. The short chart uses the upstream grid, so subtracting the short row from a full row does not reconstruct the outer band.

With the [first 13](relay-results.md) included, the two runs total 2,023 guides and 2,228,561 eligible outer rays. Wide v5 → Relay changes hits on the target from 2,013,405 to 2,067,372 (90.35% → 92.77%) and hits on other IDs from 97,590 to 39,410 (−59.6%). Nearby guides and positions are correlated. Repeated samples on another ID may describe one excursion.

## Reproduce

Use the [pinned Scroll Trace setup](relay.md#run) and run `python3 -m recto.winding.relay_check_test local-cache --temporary`. We used three CPU processes on disjoint regions, one PyTorch thread each, and concatenated the per-trace and per-vertex arrays in sorted region order before ranking. Region names refer to the public [Spatial v5 validation panel](https://github.com/RadmehrVafadar/scroll-trace/blob/38d6f8e437cdcd8978516e0b15588d3759ad276e/docs/surface-spatial-validation.json). Relay uses five network calls versus one for Wide. Ranking adds no network calls. We did not measure human review time or the effect of any corrections.

Data used in the preparation of this comparison were obtained from the **EduceLab-Scrolls** dataset. Parsons, S., Parker, C. S., Chapman, C., Hayashida, M., & Seales, W. B. (2023). *EduceLab-Scrolls: Verifiable Recovery of Text from Herculaneum Papyri using X-ray CT.* ArXiv [Cs.CV]. [doi:10.48550/arXiv.2304.02084](https://doi.org/10.48550/arXiv.2304.02084). Credit the Vesuvius Challenge for the Scroll 1 volumetric instance labels and the Scroll Trace author for the fixed regions and scoring protocol. Follow the [data terms](https://dl.ash2txt.org/LICENSE.txt) before fetching. All CT, masks and individual scan-derived paths stay local.
