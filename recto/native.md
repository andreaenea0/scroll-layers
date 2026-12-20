# Review a VC3D edge extension

[revise.cjs](revise.cjs) takes two snapshots of the same surface, before and after extending a single edge. It finds the original grid even when the canvas grew. The command adjusts only connected, newly added points in the chosen direction. It writes a new TIFXYZ with its own UUID and leaves both input directories and the object store untouched.

**[Use the browser version](desk/README.md)** for a local folder picker, interactive CT sections and a downloadable review copy. For the commands below use Node.js 20+ from the root of this checkout. Only a public CT volume or a local cache is needed for the correction. The example uses PHerc. 139. Choose the matching CT from [seven supported scans](field.md). For fine-grid FoldBridge walks see [the separate 13-case comparison](foldbridge.md). The [44-case results](carry.md) apply specifically to the fine-grid PHerc. 139 GrowPatch experiment.

**Check the grid pitch.** At a pitch near five voxels, persistent correction improved [19 of 20 new GrowPatch extensions](spatial.md) on PHerc. 139. With FoldBridge at a pitch of 20 voxels, [13 of 25 windows lost accuracy](field.md#results) at the two-voxel threshold. On a coarse grid, retain the original walk and treat the revised version as a second proposal for inspection.

## Try it with real inputs

```sh
node recto/demo.cjs out/w058 --fetch
node recto/revise.cjs 139 out/w058/approved.tifxyz out/w058/growpatch.tifxyz \
  right out/review --offline out/w058/ct --calibrate
```

This reuses the [demo](fixtures/README.md) CT blocks. Compare the digest in `out/review/result.json` with `refined.sha256` in `out/w058/after/result.json`. Both commands should give `a91d07091d79e5592cd84ab7998d40d9c40994716bf4de82b3398ac028ea791a` with 1,600 approved and 1,600 adjusted vertices. This comparison uses the original calibration mode. For long extensions the default in `revise.cjs` is [persistent correction](carry.md).

## Use your own snapshots

If you have TIFXYZ exports, skip directly to the last command. With a [VC3D object store](https://github.com/ScrollPrize/villa/tree/728f25be9a086c530cfaed82836b3da0036dc1db), set `DB` to your store, `UUID` to the surface ID and `OLD` and `NEW` to its version numbers. The export directory must already exist and the destinations should be new.

```sh
mkdir -p snapshots
vc_object_export --db "$DB" --uuid "$UUID" --version "$OLD" --output snapshots/before.tifxyz
vc_object_export --db "$DB" --uuid "$UUID" --version "$NEW" --output snapshots/after.tifxyz
node recto/revise.cjs 139 snapshots/before.tifxyz snapshots/after.tifxyz \
  right out/edge --fetch ct-cache
```

Use the edge in **grid coordinates**. Right means increasing column index. Down means increasing row index. Left and up decrease those indices. `--fetch` reads only the needed level-zero CT blocks from the public bucket. Requests reveal approximate block locations to the server. Pass `--offline ct-cache` to use an existing cache without network access.

For a separate trial starting from an approved patch, the following can create a proposal with the [VC3D edge walker](https://github.com/ScrollPrize/villa/tree/728f25be9a086c530cfaed82836b3da0036dc1db). Set `M7` to the matching surface prediction Zarr directory. The CT correction can run on a different machine from the walker.

```sh
vc_extend_edge --input snapshots/before.tifxyz --output snapshots/foldbridge.tifxyz \
  --normals-volume "$M7" --sides right --cells 10 --rounds 4 --threads 1 \
  --walk-mode foldbridge --foldbridge-preset m7
node recto/revise.cjs 139 snapshots/before.tifxyz snapshots/foldbridge.tifxyz \
  right out/foldbridge --fetch ct-cache
```

## Inspect the proposed change

1. Load `out/edge/review.tifxyz` as a separate surface in the same scan. Keep the uncorrected extension for comparison.
2. Go to the XYZ coordinates in `out/edge/result.json` under `largest.focus`. This is the largest proposed displacement, in native voxels. It identifies where to start inspecting the change.
3. In the native cross-sections, follow the sheet outward from the junction. Compare both surfaces at bends, tears, large shifts and the far edge. A correction can follow the wrong layer if the original proposal already switched sheets.
4. Check `adjusted` and `skipped`. Incomplete walks can leave short or disconnected strips unchanged. The output contains all coordinates from the second snapshot except for the adjusted positions. Inspect the result before incorporating any changes.

## Supported inputs

- Use two TIFXYZ snapshots at the **same grid spacing** in one native volume. The [scan table](field.md) lists the volume ID for each key. Check the volume yourself for files without volume IDs.
- The second snapshot may pad the first. Approved and protected coordinates must still match exactly. Cropping, regridding or reoptimizing the old surface requires a different comparison. For GrowPatch use a proposal on the same grid as the approved input, such as the benchmark's `grown/surface`.
- Use little-endian uncompressed single-channel float32 strips in `x.tif`, `y.tif` and `z.tif`. Coordinates are positive or all −1. The `scale` pair in `meta.json` should describe a pitch near 5, 10, 15 or 20 native voxels on both axes. A coarse proposal is sampled internally at roughly 5-voxel steps inside the same visible faces. Only existing new nodes are written back.
- Optional `mask.tif` and `growth_exclusions.tif` use uncompressed 8-bit strips on the same grid or an integer multiple. A visible position requires mask 255 everywhere in its footprint and exclusion value zero. Protected coordinates remain fixed. Other TIFF channels from the proposal are copied as-is, so recompute derived attributes that depend on XYZ. Non-TIFF caches are omitted.
- The fit needs an overlapping approved band and at least five samples across and along the rim after subdivision. Gaps split the fit. Use local steps up to 1,024 samples along the rim, 640 in depth and 150,000 in the bounding rectangle, including the support band. Thin fragments with insufficient support are left unchanged.

[Native CT solver](README.md) · [Fine-grid benchmark protocol](refit.md) · [Data credits](../DATA_SOURCES.md)
