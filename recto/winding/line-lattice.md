# Extra CT context on PHerc. 172

[Fixed follow-up](https://github.com/andreaenea0/scroll-layers/blob/eb529e4c6eb09e18f1e8fdf05e249d158409f745/recto/winding/ink-line172-results.md#interlaced-follow-up) · [Measurements](line-lattice.json) · [Reference, versions and attribution](ink-line172.md)

The second grid improves both full-strip comparisons on the 4,800-pixel strip. The weakest third is still the right. **Three of the four numerical targets** pass. We miss the November mean target by 0.00515.

## Results on all 3,768,000 positions

All methods below use Reader V3 on the same 2024 CT reconstruction. Values are Pearson correlations with public TimeSformer maps after smoothing with σ 4 pixels. The two targets from the [ink3d comparison](https://github.com/yuichi916/vesuvius-ink3d/blob/770107e72c785aa202f92a31e0ed4d9a7c7f85fc/RESULTS.md#pherc0172--a-line-of-text-from-ct-crops-alone) are >0.783 and >0.772 for mean and max respectively.

| Method | Cubes | July mean ±3 | July max ±2 | November mean ±3 | November max ±2 |
|---|---:|---:|---:|---:|---:|
| Original | 282 | 0.79832 | 0.78841 | 0.70800 | 0.69663 |
| Direction | 282 | 0.83456 | 0.83123 | 0.76320 | 0.75983 |
| Direction + second grid | 534 | 0.84773 | 0.84359 | 0.77785 | 0.77435 |

On the November map, left, middle and right mean ±3 correlations are 0.81914, 0.77562 and 0.74540. After subtracting a σ 40 px background, the full-strip result is 0.58066 (from 0.55804). Excluding pixels black on either reference changes the November mean to 0.77850. The 534 crops cost 8,782 reader calls. Same CT-only direction rule, offsets and tent weights. [Reproduction commands](ink-line172-results.md#interlaced-follow-up).

The external report uses 158 fewer positions. It does not specify the exact reference and mask. Image correlation can reward shared background and artifacts. We are measuring agreement with published scores. This strip cannot establish new text or a win on independent ink labels.

## Budget test fixed before the next inference

Keep the first 534 crops and add exactly 376. Place two new stride-192 grids with offsets (48,144,48) and (144,48,144) in ZYX. From each take 188 cubes with the largest sum of geometric tent weights over unshifted evaluation positions. The selection uses the mesh for scheduling. The reader receives only raw CT. No new direction rule, calibration, registration or reference selection. This is a further development test on the same 2024 strip.

This gives the same count of 910 crops reported for ink3d. The layouts and costs per crop can differ. The plan has 245,436,058 crop samples over 26,376,000 depth queries. Compare the same four thresholds on full support. Keep the 534-crop cache in place.

```sh
python3 -m recto.winding.line_budget line --scan 0 --plan
python3 -m recto.winding.line_budget line --scan 0 --fetch --weights reader-v3.pth
python3 -m recto.winding.line_budget line --scan 0 --score
```

[Planner and runner](line_budget.py). Credit to the tracers, Angelotti et al., the Vesuvius Challenge teams, the TimeSformer contributors, Domenico Russo, ViewsEngineer and EconLearn. Numerical measurements CC BY-NC 4.0, original code MIT.
