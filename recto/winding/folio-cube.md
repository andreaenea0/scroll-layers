# Can the same 3D score field support six different surfaces?

This is a fixed follow-up to the [PHerc. 211 development strip](folio-211.md). We have already used the strip for fitting guided surfaces and tested the reader on those fits. Here the predictor sees only raw CT crops. We will measure how much of the published ink signal remains at six sets of coordinates, without rendering any of their surfaces for inference.

## Plan before collecting 3D scores on the strip

Use the same 119,768 interior samples and the public Argus v3, Reader v4 and S43 images. Project along the estimated normals of the reference (centered finite differences, missing positions interpolated along a row for normal estimation only) by +12 and −12 voxels. Also use the matched points on Cubic, CT edge loft and Folio from the earlier test. The mesh defines evaluation locations and the available CT footprint. It does not go into [Ink Cube](ink-cube.md). The three guided surfaces still need marks.

- **Main test.** On the published mesh, require higher Pearson correlation with the published **Reader v4** prediction than at either displaced probe. Require that querying the Folio fit also beats querying either control fit against Reader v4. This uses a different model for the reference than the Argus v3 checkpoint in our 3D predictor.
- Report all 18 correlations, the fraction where the score on the published mesh exceeds the average of the two displaced scores, and the number of predictions requiring a secondary lattice. The latter is determined by raw block availability alone. No threshold tuning.
- The strip is a known development example. Samples overlap and model errors can be shared. This is a geometric localization and signal preservation check, not human reading accuracy. A displaced location can also contain real ink.

Use the same verified 468 raw blocks. Query fully available 256³ tiles at stride 192, anchored at ZYX (8576,0,0). At locations where **no** such tile is complete, use stride 128 with the same anchor. Each lattice uses the usual tent-weighted average of trilinear samples. This is one field, evaluated lazily. Different queries cannot change the value at any given location. The geometric preflight found 60 tiles on the main lattice and 21 on the secondary one, covering all 718,608 probes.

## Replay

Follow the [strip setup](folio-211.md#reproduce) to obtain the CT, segment, checkpoint and dependencies. Keep the score cache local and dedicated to this model and experiment.

```sh
python3 -m recto.winding.folio_cube cache/211 cache/211-scores \
    --weights cache/argus-v3.pth
```

[Code](folio_cube.py) · [Data and credits](folio-211.md#reproduce)
