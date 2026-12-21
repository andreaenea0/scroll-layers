# Which sheet does a reviewer get on PHerc. 139?

[Fixed plan](https://github.com/andreaenea0/scroll-layers/blob/ad3ef334a7f727ca97ec56b52a777b3bff295dce/recto/winding/ink-hunt-139.md) · [Code](ink_hunt_139.py) · [Per-tile counts](ink-hunt-139.json) · [Try Ink Hunt](ink-hunt.md)

**The primary test failed.** On CubeInk's twelve supervised CT cubes, our Vote shortlist reaches **44.25%** of marked positions within four voxels on average. Peak reaches **45.69%**. Vote covers more marked positions when pooled, but the test gave every cube equal weight. On five cubes none of its first three surfaces touches even one marked position within four voxels. Its first proposal is stronger on average than the other first proposals. This is a different picture from [our earlier crops](ink-hunt-results.md).

### Retrieval from CT alone

Each number below is a percentage averaged over the 12 cubes. The entries in a triplet use two, four and eight voxels respectively. The cell count sums all quadrilaterals over all three proposals. On these cubes the best individual grid chosen with hindsight matches the union at four voxels for every method.

Method | Ink, first grid | Ink, top three | Blank, first grid | Blank, top three | Cells
---|---:|---:|---:|---:|---:
Center | 5.57 / 10.60 / 14.29 | 10.50 / 18.60 / 35.87 | 4.46 / 6.76 / 10.10 | 5.51 / 14.41 / 27.34 | 599,369
Peak | 16.01 / 23.32 / 26.64 | 28.26 / 45.69 / 55.56 | 16.96 / 23.99 / 25.21 | 27.03 / 49.71 / 62.69 | 551,252
Weighted | 12.39 / 23.86 / 32.45 | 22.33 / 40.52 / 63.02 | 19.47 / 24.08 / 29.04 | 32.91 / 48.76 / 61.58 | 604,279
Vote | 19.83 / 29.03 / 33.86 | 31.26 / 44.25 / 63.03 | 24.78 / 31.06 / 33.73 | 32.92 / 48.56 / 63.68 | 601,105

A blank position can be on the target sheet. The coverage columns measure proximity, regardless of the color of the trace. All 169,816 supervised positions count, including the 48,513 blanks. The following table shows the number of marked positions reached within four voxels.

Cube | Center | Peak | Weighted | Vote | Marked
---|---:|---:|---:|---:|---:
w039-31-31 | 0 | 4616 | 0 | 0 | 10509
w039-35-20 | 3082 | 5270 | 5264 | 6280 | 10833
w039-35-22 | 0 | 10539 | 10513 | 10024 | 10801
w040-10-19 | 0 | 0 | 0 | 0 | 7596
w040-26-17 | 6387 | 4557 | 5167 | 0 | 6464
w040-45-23 | 0 | 0 | 0 | 2857 | 10103
w041-15-5 | 66 | 0 | 277 | 0 | 9736
w041-16-14 | 0 | 698 | 7728 | 7470 | 11273
w041-41-34 | 13048 | 11379 | 10669 | 12242 | 13702
w044-30-28 | 0 | 0 | 0 | 0 | 10360
w044-35-32 | 0 | 10402 | 1544 | 10490 | 10490
w044-36-22 | 0 | 9368 | 9099 | 9090 | 9436
Pooled | 22,583 | 56,829 | 50,261 | 58,453 | 121,303

### Which side comes up first?

A second test uses four paired tiles in three CT contexts. Vote reaches the ink first in **7,238 of 9,536** comparisons. It misses both endpoints in the other 2,298. The competing proposals are made from the same raw cube. The endpoint positions enter only after the surfaces are fixed. The [counts](ink-hunt-139.json) include rank-by-rank tables. Row four or column four means unreached.

Method | Marked first | Blank first | Same hit rank | Neither
---|---:|---:|---:|---:
Center | 0 | 2,474 | 0 | 7,062
Peak | 2,876 | 0 | 0 | 6,660
Weighted | 2,721 | 0 | 0 | 6,815
Vote | 7,238 | 0 | 0 | 2,298

These positions are strongly related. All marks lie on w040, all paired blanks on w041. A preference for one turn could look excellent on this sample.

### Scoring at given coordinates

Here the evaluator knows precisely where to query the score field. This is easier than retrieving an editable surface. **CubeInk v3 wins on the 12 cubes.** Compare AUC for the maximum within ±4 voxels, center, average within ±3, mean of the ±12 probes and CT alone. AP is average precision for the maximum. All are equal-cube means. CT control AUC agrees to 15 decimals.

Method | Max ±4 | Center | Mean ±3 | AP | Off ±12 | CT
---|---:|---:|---:|---:|---:|---:
CubeInk v2 | 0.78505 | 0.78407 | 0.79467 | 0.90581 | 0.42849 | 0.50324
CubeInk v3 | 0.79265 | 0.81163 | 0.81190 | 0.89954 | 0.40843 | 0.50324
Ink Cube, axis-free | 0.72525 | 0.74343 | 0.74519 | 0.84975 | 0.56105 | 0.50324

On the paired test the center scores put the marked endpoint higher **9,536 times**. The max-band comparison ties CubeInk v3. No ties between endpoints occurred for these methods.

Higher on the marked endpoint | Max ±4 | Center | Mean ±3
---|---:|---:|---:
CubeInk v2 | 9,347 | 9,356 | 9,429
CubeInk v3 | 9,501 | 9,521 | 9,522
Ink Cube, axis-free | 9,501 | 9,536 | 9,536

### Reproduce

Credit to [karansaptarshi and the CubeInk contributors](https://github.com/karansaptarshi/cubeink/tree/ab629a567743fe80ced87f3bcfb4997a773bdab8) for the selection, tests and [published v2/v3 tables](https://github.com/karansaptarshi/cubeink/tree/ab629a567743fe80ced87f3bcfb4997a773bdab8/scores). Follow their data terms and setup at this revision. Run `python3 fresh.py` and `python3 layers.py` inside that checkout using the frozen manifests. Keep the data local. Use the [Ink Cube environment](ink-cube.md#quick-check-on-pherc-841) and scikit-learn here. From the Scroll Layers root run

```sh
python3 -m recto.winding.ink_hunt_139 ../cubeink --weights cache/argus-v3.pth --fetch-weights
```

The runner checks the manifests and array digests. Our CPU run streamed the CT and verified the same digests, reusing predictions for the shared cube. No upstream detector or labeled coordinates are needed to make the predictions. These systems use different networks and pipelines. A score difference does not isolate a causal effect of the surface representation. [Selection, metrics and credits](ink-hunt-139.md) · [Data terms](../../DATA_SOURCES.md)
