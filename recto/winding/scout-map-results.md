# One extra center, fewer complete views on PHerc. 343

[Bends](scout-map.md) ranked review windows from nerln's saved Reader V3 map without any location guides. With 14 windows, it reached **8 of 18 published centers**. All three controls reached 7. But only 5 of the 18 boxes had at least half their area in one Bends window. The single-direction Scout control did that for 7. For someone who needs to see more of the sign, the control is a serious alternative.

[Protocol and implementation fixed before scoring](https://github.com/andreaenea0/scroll-layers/blob/1a4799dec607bfd98926777db5cec7fddd6a1b82/recto/winding/scout-map.md) · [Numerical results](scout-map.json) · [Generate the queue](scout-map.md#make-a-queue)

Each entry gives **center hits / half-box hits**. All 18 sites stay in the denominator. The 250 random priority orders are summarized separately by center hits.

| Area ceiling | 5% | 10% | 20% | 40% |
|---|---:|---:|---:|---:|
| Number of windows | 3 | 7 | 14 | 29 |
| Mean intensity | 3 / 2 | 6 / 5 | 7 / 6 | 12 / 9 |
| Mean squared intensity | 3 / 2 | 6 / 5 | 7 / 6 | 11 / 8 |
| One-direction Scout | 3 / 3 | 6 / 6 | 7 / 7 | 11 / 10 |
| Bends | 2 / 2 | 6 / 4 | 8 / 5 | 13 / 10 |
| Random mean, centers | 0.780 | 1.928 | 3.520 | 7.016 |
| Random 5th–95th percentiles | 0–2 | 0–4 | 1–6 | 4–10 |

The primary center criterion passed by one site. At the smallest budget Bends lost by one. Moving every target by up to half a pixel per axis in the specified nine combinations left all four primary counts unchanged. With 14 windows, three of the 250 random lists reached eight or more centers. These lists characterize unassisted navigation on the same map. They are not independent validation scrolls.

The map contains 10,835,600 supported pixels and 9,578 eligible window centers. The 20% ceiling permits 14 disjoint squares of side 384. Charging every pixel, including missing areas, gives 2,064,384 pixels or **19.05%**. Full-page Reader V3 inference has already taken place. This budget does not measure computation or time at a workstation.

We ran the JavaScript module on the original ZIP and fixed all 254 queues before fetching the pinned public box JSON for scoring. We independently recomputed center and half-area intersections on the four ranked lists. This was an in-memory V8 run with a raw deflate reader. The separate Node CLI includes input digest checks. No target locations, text or images are included in these results.

Only this one selected surface and one published Reader V3 map were tested. The associated [opposed Argus study](scout-343.md) has different inputs and controls. These counts do not resolve it.

[Data attribution and terms](scout-map.md#score-after-ranking) · Credit the Vesuvius Challenge, Angelotti et al., Nieuwlaar, nerln and domenicor046. Derived counts use [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/).
