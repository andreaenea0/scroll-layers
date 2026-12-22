# Give the tracer one coarse location in the scan

[Ink Window](ink-window.md) selects from 21 reconstructions, given a corridor of boxes picked from annotation coverage. The pattern of boxes is a substantial clue. We will **remove that pattern**. The requested location is a single 64³ cell, roughly 0.6 mm across. The algorithm receives only a rectangular 448³ CT crop centered on that cell, and matching public M7 where available. This is like pointing to a region of interest without choosing a precise sheet. It is still a spatial hint.

The experiments on these scrolls, including the first corridor results on 9B and 841, and the 17 box positions are known. This is a new perturbation and use case on familiar material. The following plan precedes fitting the new boxes or measuring results.

## Selection

Use all known sites of the original [HTC682 native panels](https://github.com/HTC682/ink-in-3d/tree/e6c80d47f83d19d056ad8aad7da31a146c3afa03), without a label filter. Bin the native ZYX positions in fixed cells by taking floor after division by 64. Order cells by decreasing count, then lexicographic ZYX. Walk down the list, retaining a location if it has at least 512 sites and its center is at least 172 native voxels from all previously retained centers. Use every resulting location, including ones entirely without annotated ink at the center. A cell starting at index `k` has center `k + 31.5`, so the 448³ crop starts at `k − 192`. There are **17 crops**. The lower corners in ZYX are

```json
{"PHerc0009B":[[7808,3904,3776],[7744,4032,3968],[7616,3968,3776]],"PHerc0841":[[14720,3776,3264],[14656,3648,3456],[14528,3968,3264],[14528,3776,3392],[14656,3904,3136],[14848,3648,3392]],"PHerc0500P2":[[5376,1664,1152],[5568,1728,1600],[5440,1728,1728],[5312,1664,1344],[5568,1728,1408],[5568,1728,1216],[5312,1664,1536],[5632,1728,1792]]}
```

All fits use eight 256³ tiles with stride 192, covering the whole cube. No point, surface, orientation, prior predictions or labels are supplied. Use the same frozen 21 levels and the same public M7 releases on PHerc. 841 and 500P2. Use CT tilt on 9B. Evaluate the top choice and all three [controls](ink-window.md#fixed-procedure) without changing the order. The first control selects the closest valid level to the balanced center, the second maximizes the box factor only and the third uses ink contrast only. Compare to the union of the three suggestions for coverage only.

## Test

For each crop use [the normal-ray rules](focus-rays.md#what-was-scored) on **all** known sites at least 16 voxels inside the CT crop. This tests where each predicted triangle is in the volume. Count a hit only within four voxels along the reference normal, with absolute cosine at least √0.5 and no ambiguity within six. For adjusted AP sample the original V3 probability at the corresponding UV and require interpolated support above 0.99999. Each missed positive reduces maximum recall. An empty output gets zero. AP and ink coverage are undefined on a crop with no labelled positives. Report these counts separately and retain its geometric score.

Average over locations within each scroll, then over the three scrolls. A successful transfer requires mean adjusted AP **above 0.30** and above both layout-only controls, at least **50%** mean positive coverage, and a higher adjusted AP than the first control on two or more scrolls. To credit the box factor require higher mean adjusted AP than contrast alone. Also report all-site coverage, continuous area, the number of cases below 40% site coverage and every individual result. Multiple overlapping crops cannot be added up as newly segmented area. Different visible surfaces may all carry writing, so even a visually strong answer may miss the designated layer.

[Data and licenses](../../DATA_SOURCES.md) · [Code and detector credits](read-one.md). Original software MIT, public data and derived measurements CC BY-NC 4.0. No imagery, readings or inferred geometry distributed.
