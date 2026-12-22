# Which layer does one click reach?

With one simulated XYZ mark on each of three panels, the correction brought **120,010 of 135,310 labelled ink sites** within four native voxels, up from 65,637 with the same starting grids. The equal-panel mean rose from **49.12% to 91.83%**. The largest connected area of correctly reached quads rose from **6.695 to 12.625 mm²** and adjusted average precision from **0.35158 to 0.55106**.

**PHerc. 841 passed all three transfer criteria** at the original mark. **The comparison to three marks failed on adjusted AP.** A four-voxel perturbation of the 841 mark also led to a severe error. The [run instructions](ink-phase.md), [fixed decisions](https://github.com/andreaenea0/scroll-layers/blob/c25544057517f09d2b25bed71b52ab5c61174db5/recto/winding/ink-phase.md#locked-transfer-and-comparison), [all 15 trials](ink-phase-results.json) and [earlier multi-mark comparison](ink-slope-results.md) are public.

## Same point and crop layout

The one-mark control is Ink Slope. On 9B the correction fits the tilt and peak of local CT texture. On 500P2 and 841 it also has access to a registered M7 surface prediction. It integrates phase differences and chooses a layer near a local ridge. The method is fixed by data availability. The 9B M7 release is for a different acquisition.

| PHerc. | Within four, all sites | Ink within four | Largest mm² | Adjusted AP |
|---|---:|---:|---:|---:|
| 9B, development | 26.19% → 89.20% | 5,088 → 17,253 | 1.349 → 4.644 | 0.27833 → 0.44357 |
| 500P2, development | 31.37% → 81.49% | 33,959 → 71,192 | 6.586 → 18.757 | 0.32781 → 0.63232 |
| 841, transfer | 78.13% → 91.91% | 26,590 → 31,565 | 12.150 → 14.475 | 0.44859 → 0.57727 |

The 841 comparison used all 171,434 eligible positions and 34,162 positives. It gained **4,975** positives and **2.325 mm²** of connected reference material. The new result reaches 30,534 of 33,131 positives at least 64 voxels from the mark, up from 25,559. We withheld this panel from developing this correction. We knew earlier results on 841. No claim is made about exclusion from the training of upstream models.

| Method | Marks per panel | Sites reached | Ink reached | Largest mm² | Adjusted AP | Distant ink |
|---|---:|---:|---:|---:|---:|---:|
| Slope | 1 | 45.23% | 49.12% | 6.695 | 0.35158 | 46.42% |
| Tilt on CT alone | 1 | 55.34% | 53.62% | 5.202 | 0.29296 | 53.05% |
| Prescribed correction | 1 | **87.53%** | **91.83%** | **12.625** | 0.55106 | **91.78%** |
| Slope | 3 | 68.41% | 83.02% | 10.162 | **0.65248** | 81.83% |
| Slope | 6 | 78.82% | 88.60% | 11.002 | 0.56797 | 87.69% |
| Slope | 12 | 84.37% | 89.35% | 11.570 | 0.53711 | 89.20% |

Each panel has equal weight in these means. The totals combine 522,481 eligible sites from 36 native CT cubes. The prescribed method reached 448,034, versus 241,118 with one-mark Slope. The number missing or more than eight voxels away fell from 140,997 to **4,766**. At a stricter two voxels the mean coverage was 59.72% against 25.68%. Positive coverage at four voxels uses a separate denominator. The denominators for distant sites exclude points within 64 voxels of any supplied mark and vary by mark count.

**Where the result is weaker.** Without M7 the CT correction reached only 19.45% of sites on 500P2 and 57.37% on 841. Its adjusted AP fell on both. The primary method uses more model input than Slope on these two panels. Average precision among reached sites is multiplied by the fraction of all positives reached. It depends on which negatives are reached too. On 9B the three-mark method had 0.80932 adjusted AP versus 0.44357 here. Gaining material does not imply better ranking. The reader is frozen [Reader V4](ink-first.md) in every row.

## Sensitivity to where a person clicks

Each trial starts again from the displaced point, including the first fit. Displacements are native voxels on that panel's depth axis. The first three numeric columns show the percentage of all reference sites within four voxels, separately for each panel. The last two show the mean percentage of labelled ink reached.

| Displacement | 9B | 500P2 | 841 | Corrected ink | Slope ink |
|---:|---:|---:|---:|---:|---:|
| −4 | 75.67% | 80.43% | 90.29% | 89.77% | 37.06% |
| −2 | 87.64% | 80.95% | 91.96% | 92.17% | 41.54% |
| 0 | 89.20% | 81.49% | 91.91% | 91.83% | 49.12% |
| +2 | 90.67% | 80.63% | 91.72% | 87.92% | 48.99% |
| +4 | 83.04% | 79.20% | **16.01%** | 63.84% | 37.62% |

At +4 on 841 the first integer phase decision changed by one cycle. **104,497** sites were missing or more than eight voxels away. The largest correctly covered patch shrank to 2.475 mm². A high local peak and a precise fit at the click did not prevent that failure. Inspect the proposed surface at a second location before using it. The sensitivity test uses just one lateral position per scroll. It does not measure human tracing speed.

## Reproduction and scope

Run the [panel command with jitter](ink-phase.md#locked-transfer-and-comparison). The score file is keyed by displacement, then panel. Its methods are `slope`, `ct` and, on the two available scans, `m7`. The unshifted runs include ink ranking. The other runs measure geometry and coverage. No coordinates of further marks, transcriptions or new readings are distributed. All reference geometry was used only for the prescribed evaluation, crop layout and simulated point.

The zero-shift M7 regions used 72 and 125 native blocks on 500P2 and 841. Neither included a decoded all-zero block. The numerical report includes SHA-256 digests of the profile arrays and of the concatenated block digests. Measurements and derived data under [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). [Sources, authors and upstream model caveats](ink-phase.md).
