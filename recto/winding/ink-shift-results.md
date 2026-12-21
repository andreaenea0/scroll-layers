# Reuse one ink map after changing the surface

On PHerc. 306B, **carrying one depth-zero prediction to another reconstruction** gave a correlation of **0.94010** with the fresh prediction on the second surface. The two charts have different shapes, orientations and sampling densities. The preview needs neither the CT nor a model run. **Our proposed depth correction failed the primary test.** It reduced the correlation to 0.93585 and increased the root mean square error. Start with one map.

[Method and tests](ink-shift.md) · [Plan before comparisons](https://github.com/andreaenea0/scroll-layers/blob/55e8a3122d23ea14393c95f33bae5d4ace620c0a/recto/winding/ink-shift.md) · [All scores, subsets and counts](ink-shift.json) · [Input release](https://github.com/daviddemeij/pherc0306b-partial-letters-w040/tree/9aee0e66f3d7c437329104ec961623c4f0d181a5)

## Try the transfer

Use a recent Node.js release, for example Node 22. There are no package dependencies. From the root of Scroll Layers, supply the checkout location as `data`. This example reads just the two TIFXYZ surfaces and one existing prediction. Use a new output directory.

```sh
git clone https://github.com/daviddemeij/pherc0306b-partial-letters-w040 data
git -C data checkout 9aee0e66f3d7c437329104ec961623c4f0d181a5
cp recto/winding/ink-shift-306.json data/preview-spec.json
node recto/winding/ink_shift_file.mjs preview data/preview-spec.json preview
```

- `scores.tif` is a float32 image in the **target** canvas at the original score scale (here 0 to 255). `offset.tif` is the signed displacement in native voxels. Both store NaN where no match was found.
- `mask.tif` is an 8-bit coverage image. In single-map mode 255 indicates a match and 0 no match. In multi-depth mode 127 marks matches outside the depth range. `preview.json` records settings and counts. Keep the mask with the scores.
- The example outputs 2,570 × 1,511 pixels. Compare against the top left of the 2,624 × 1,536 prediction, which includes render padding. The released piece receives a special resampling step before rendering.

### Use a different surface pair

Edit [the example JSON](ink-shift-306.json). Paths are relative to that JSON. Set `volume` to the scan ID. Verify both inputs are already in its level-zero frame. Both must be in native XYZ units. Remove `resample` for standard TIFXYZ. The special `"pitch"` mode reproduces the source authors' near-unit pitch convention for the target. For a standard chart the scale is nodes per native pixel. For the input and output specify the native canvas origin and dimensions as `x,y,w,h`. The output can cover just a changed portion. Keep the geometries in the same scan even if the image frames differ. Do not feed rotated, mirrored or contrast-stretched display images.

The example maps list has one depth-zero file. For a depth experiment, provide consecutive maps at one-voxel intervals in ascending order, set `first` to the signed depth of the first map and specify an approximate XY scroll axis. Omit `axis` to use the source's positive column-cross-row normal. Check the original render convention. Use `radius` to restrict the search distance in voxels (default 6). In tightly packed material, even a close point can be on the wrong sheet.

The file reader accepts single-plane little-endian grayscale TIFF and BigTIFF, uncompressed, LZW or deflate, with float32 coordinate planes and uint8 or finite float32 predictions. It uses invalid XYZ coordinates to identify missing points. **It does not interpret separate validity or exclusion masks.** Bake exclusions into the input coordinates on a working copy before using this tool. Use trusted local files. The index is intended for bounded source patches and coarser grids. Dense full scrolls can exceed memory.

## Reproduce both comparisons

```sh
node recto/winding/test_ink_shift.mjs
node recto/winding/test_shift_tiff.mjs
node recto/winding/ink_shift_file.mjs check data
node recto/winding/ink_shift_file.mjs check data --blind
```

The check command loads the maps from both reconstructions. The ordinary preview has no access to the second prediction. We tested the JavaScript kernels on V8 with in-memory file inputs, including decoding the original TIFFs and rereading all three output planes. The tests of the command wrapper used in-memory filesystem calls. A separate shell invocation of Node was unavailable for this run.

## Results

The target had 2,741,770 centers supported by the reconstruction. 1,764,730 had a complete source cell within six voxels and 1,763,234 also had map support. **978,536 centers have no output.** We excluded four unusually stretched source cells. All methods use the same positions. Correlation is Pearson's r. RMSE uses scores divided by 255. Dice compares scores of at least 0.5 in both maps. The reverse-layer control has far fewer high scores.

| Preview | Reading r | RMSE ↓ | Dice | Reverse r | RMSE ↓ | Dice |
|---|---:|---:|---:|---:|---:|---:|
| Zero depth | 0.94010 | 0.04797 | 0.86432 | 0.60734 | 0.03809 | 0.16501 |
| Signed shift | 0.93585 | 0.04941 | 0.84894 | 0.63088 | 0.03792 | 0.37043 |
| Saved depth pair | 0.93580 | 0.04902 | 0.84569 | 0.61296 | 0.03986 | 0.31450 |
| Reversed shift | 0.93154 | 0.05097 | 0.85081 | 0.52709 | 0.04095 | 0.04180 |
| Fixed −4 | 0.91207 | 0.05774 | 0.80481 | 0.41912 | 0.04455 | 0.32483 |
| Fixed −3 | 0.92595 | 0.05343 | 0.83247 | 0.53921 | 0.03827 | 0.53496 |
| Fixed −2 | 0.93438 | 0.05030 | 0.84330 | 0.60250 | 0.03628 | 0.42817 |
| Fixed −1 | 0.93451 | 0.05000 | 0.84677 | 0.60482 | 0.03729 | 0.23975 |
| Fixed +1 | 0.93226 | 0.05041 | 0.85996 | 0.56777 | 0.04179 | 0.13523 |
| Fixed +2 | 0.90525 | 0.05987 | 0.78230 | 0.50833 | 0.04451 | 0.13400 |

On the reading face, 194,254 target locations met the 0.5 threshold. The one-map preview recovered 161,992 of them and marked another 18,596. Even on the 441,136 positions displaced by two voxels or more, the shift lowered correlation from 0.9229 to 0.9138. In 122 eligible spatial blocks, the shift improved both primary metrics in 46. On reversed layers it improved both aggregate measures, with both improving in 50 blocks. The reversed layers are a control on the same scan.

The two reconstructions also differ in orientation, resampling, tiling and context. Both predictions share a scan and Reader v3. Matching a model output can preserve its errors. These measurements do not show better reading, correct sheet identity or equivalent performance on other scrolls.

[Related work on PHerc. Paris. 4](https://github.com/okxalt/phercparis4-ink-transfer/tree/ec1af2f3a798bba93d410a62bc5692e1251e34d9) transfers scores across gaps in a particular June layout. We tested overlap between spiral-fit and ScrollFiesta charts on PHerc. 306B. The tasks and metrics differ.

Credit the Vesuvius Challenge, David de Meij, Nicolas Brown, Nataliia Bazaka, Reader v3, Socratic and ScrollFiesta. [Data and derived results are CC BY-NC 4.0](ink-shift.md#credit-and-terms). No predictions or readings are distributed.
