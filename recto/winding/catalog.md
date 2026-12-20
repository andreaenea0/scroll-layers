# Which gaps between numbered surfaces need review?

[Run the reconstruction](README.md) · [Compare with the second scan](fine.md) · [All measured counts](catalog.json) · [Reproduce the survey](catalog.py)

We checked the **36 consecutive pairs** of PHerc. 139 meshes w023 to w059 in the 9.362 µm acquisition. Two pairs overlap on most of their vertices. They have very different surroundings.

- **w041 and w042.** 62,189 of 103,619 vertices from w041 are within four voxels of w042. In reverse it is 62,553 of 99,050. Complete quads with all four vertices this close cover 20.0738 and 20.4339 cm² in the two directions. A single intermediate proposal between 41 and 43 fails the peak test. The step from 42 to 43 looks more like an ordinary interval.
- **w045 and w046.** The same calculation gives 88,244 of 104,044 and 88,364 of 104,361, covering 32.0107 and 32.0069 cm². Here the next nominal step from 46 to 47 has a separate interior M7 peak on **84.12%** of active rays. Going directly from 45 to 47 gives **92.08%**. This motivates the [intervening surface candidate](results.md).
- No other step has a majority overlap in both directions. No other consecutive pair has a separate M7 peak on half the active rays. Local problems can still be large. For example, [w034 and w036 have reported ordering issues](https://github.com/ScrollPrize/villa/issues/2167).

The checks are exploratory and concern native T2 registered meshes. [nerln's original duplicate report and later discussion](https://github.com/ScrollPrize/villa/issues/1547), [damsolanke's spacing analysis](https://github.com/damsolanke/winding-model-eval/blob/main/REPORT.md) and [Ghostkit](https://github.com/ScrollPrize/villa/issues/3060) identified the problems. This survey compares the geometry and intervening material evidence under one measurement convention. Close contact alone does not distinguish an overlapping trace from crushed sheets. Do not delete, merge or renumber surfaces based on these flags.

## Four two-step contrasts

| Pair | Within 4, lower | Within 4, upper | Median step | Active rays | At least one peak |
|---|---:|---:|---:|---:|---:|
| 40–42 | 7.25% | 7.80% | 19.396 | 88,309 | 32.21% |
| 41–43 | 6.68% | 6.65% | 16.031 | 90,626 | 22.16% |
| 42–44 | 0.57% | 0.53% | 31.527 | 92,506 | 85.06% |
| 45–47 | 0.61% | 0.62% | 34.076 | 94,128 | 92.08% |

The fixed one-sheet solver declines 40–42 and 41–43. It accepts 42–44 and 45–47. Using the middle public grid only for comparison, it covers 51.43% of w043 within two voxels and just 7.53% of w046. A low agreement with the overlapping w046 is expected. It does not validate an alternative trace. The [three-sheet test](../stack/results.md) still scores all three ranks of 40–44 exactly as planned.

## All consecutive pairs

| Pair | Within 4, lower | Within 4, upper | Median step | Active rays | At least one peak |
|---|---:|---:|---:|---:|---:|
| 23–24 | 9.83% | 9.41% | 18.985 | 77,059 | 8.96% |
| 24–25 | 9.13% | 8.73% | 19.630 | 80,064 | 7.79% |
| 25–26 | 11.01% | 9.75% | 15.102 | 84,981 | 4.67% |
| 26–27 | 16.07% | 16.64% | 12.417 | 90,075 | 7.72% |
| 27–28 | 11.68% | 11.52% | 14.912 | 90,550 | 7.59% |
| 28–29 | 11.68% | 11.85% | 14.387 | 92,576 | 6.18% |
| 29–30 | 11.69% | 11.78% | 13.373 | 92,603 | 5.96% |
| 30–31 | 9.75% | 10.08% | 15.149 | 95,350 | 9.04% |
| 31–32 | 13.71% | 13.60% | 12.097 | 91,376 | 7.93% |
| 32–33 | 9.51% | 9.52% | 12.106 | 97,564 | 11.14% |
| 33–34 | 8.06% | 7.90% | 11.785 | 99,530 | 8.79% |
| 34–35 | 11.50% | 20.94% | 9.305 | 45,062 | 6.78% |
| 35–36 | 2.66% | 1.95% | 12.858 | 58,295 | 9.84% |
| 36–37 | 4.07% | 3.83% | 13.141 | 79,955 | 7.51% |
| 37–38 | 3.53% | 3.29% | 13.946 | 84,143 | 9.65% |
| 38–39 | 4.00% | 3.83% | 14.548 | 88,548 | 9.20% |
| 39–40 | 6.22% | 5.96% | 17.874 | 89,037 | 12.77% |
| 40–41 | 7.13% | 7.34% | 16.790 | 92,449 | 18.11% |
| 41–42 | 60.02% | 63.15% | 0.529 | 27,411 | 6.92% |
| 42–43 | 5.58% | 5.29% | 14.770 | 90,994 | 9.81% |
| 43–44 | 5.48% | 5.49% | 15.270 | 95,144 | 10.89% |
| 44–45 | 3.54% | 3.60% | 17.970 | 96,001 | 18.31% |
| 45–46 | 84.81% | 84.67% | 0.011 | 15,291 | 6.44% |
| 46–47 | 0.64% | 0.66% | 31.589 | 94,674 | 84.12% |
| 47–48 | 3.05% | 3.18% | 15.832 | 96,897 | 9.55% |
| 48–49 | 8.50% | 8.00% | 13.942 | 91,495 | 8.89% |
| 49–50 | 6.19% | 16.18% | 11.908 | 40,115 | 6.57% |
| 50–51 | 9.64% | 2.83% | 13.215 | 38,973 | 5.07% |
| 51–52 | 9.92% | 9.86% | 11.890 | 138,513 | 6.51% |
| 52–53 | 10.37% | 10.58% | 12.783 | 133,384 | 6.32% |
| 53–54 | 11.30% | 10.62% | 12.870 | 136,989 | 8.77% |
| 54–55 | 11.37% | 11.95% | 13.088 | 143,284 | 12.52% |
| 55–56 | 8.38% | 9.26% | 13.584 | 132,626 | 13.26% |
| 56–57 | 4.66% | 4.39% | 14.465 | 135,838 | 12.85% |
| 57–58 | 5.40% | 5.52% | 12.546 | 140,718 | 6.01% |
| 58–59 | 4.85% | 5.15% | 13.683 | 134,890 | 6.91% |

## Definitions and reproduction

“Within 4” measures the distance from each valid vertex to the closest triangle on the other surface. Each side has its own denominator. The signed median step uses paired normal rays with a valid intersection on the upper grid and absolute step below 80 voxels. The M7 peak check uses the narrower set of active rays with step strictly between 4 and 80. It requires a local maximum ≥128 at least five voxels from each end, with prominence >50 toward both ends after smoothing. A small active subset means this percentage can describe little of the overlap.

```bash
python3 -m pip install -r recto/flow/requirements.txt
c++ -O3 -std=c++17 -fPIC -shared recto/winding/distance.cpp -o recto/winding/distance.so
python3 -m recto.winding.catalog survey --fetch cache
```

Add `--focus` to limit the run to the two neighborhoods above. Input files are pinned in the [manifest](inputs.json). The [measurement records](catalog.json) give pair counts, signed step percentiles (10, 25, 50, 75, 90), the histogram of qualifying peaks from zero upward and two directed distance summaries. Each summary contains source count, counts within 2, 4 and 8, four-vertex area within 4 in cm², and distance percentiles (10, 50, 90). For accepted two-step fits `rg` gives recall and precision at two voxels against the intermediate mesh. [Sources and license](../../DATA_SOURCES.md)
