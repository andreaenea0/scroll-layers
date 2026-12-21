# Preview ink on a changed surface

After an edit or a second tracing, how much of a fresh ink prediction can we recover using the old maps alone? **Ink Shift** takes two surface geometries and a stack of saved prediction maps on the first. It returns a preview in the second chart, the signed distance sampled and a coverage mask. It needs no new CT sampling, checkpoint or GPU. The two surfaces must refer to the same scan in native coordinates. A score carried across two different sheets could look convincing. Inspect the geometry separately.

[Results and local TIFF command](ink-shift-results.md) · [Geometry and prediction code](ink_shift.mjs) · [Synthetic checks](test_ink_shift.mjs)

## Interface

The core is an ES module with no dependencies. Run `node recto/winding/test_ink_shift.mjs` for the geometry and sampling checks. Coordinate planes are contiguous row-major arrays. Grid scale is nodes per native pixel in X and Y. Each map is a single row-major array of equal shape, in consecutive increasing depth order with one voxel between planes. The score units are preserved. In the example the first map has depth −4. The canvas origins are in native pixels, with the first sample half a pixel inside the frame.

```js
import {preview} from "./recto/winding/ink_shift.mjs";

const source = {x, y, z, w: cols, h: rows, scale: [0.05, 0.05]};
const input = {x: 3776, y: 1792, w: 2880, h: 1920};
const output = {x: 0, y: 0, w: target.w-1, h: target.h-1};
const {scores, mask, offset, census} =
    preview(source, target, input, output, [4674, 4664], planes, -4);
```

Here `target` has the same structure as `source` with unit spacing. Use a smaller output frame to preview a local edit. Mask 255 means covered in depth, 127 means clamped to the nearest available plane, 0 means no match and a missing score. A zero score on a supported pixel is a valid observation. Neither mask value certifies the identity of the sheet. Use `null` for the axis to keep the sign of the source's column tangent crossed with the row tangent. The example uses an approximate XY axis to orient the normals outward by a single majority vote.

## Fixed comparison on PHerc. 306B

This plan comes after inspecting geometry and file layout, decoding inputs and testing on synthetic maps. We have measured the physical overlap. We have not scored the maps against the second rendering.

Use [David de Meij, Nicolas Brown and Nataliia Bazaka's release](https://github.com/daviddemeij/pherc0306b-partial-letters-w040/tree/9aee0e66f3d7c437329104ec961623c4f0d181a5) of two different segmentations on volume `20250521133212`, 8.64 µm. Their spiral-fit w040 and the Socratic / ScrollFiesta reconstruction Wa_p002 cover part of the same sheet. The authors selected the piece by proximity to the reference. Both sets of predictions use [Reader v3](https://huggingface.co/domenicor046/reader-v3) at the same checkpoint. This is a test of reusing predictions under changed geometry. It cannot establish the presence of actual ink, generalization to another reader or performance on new scrolls.

1. Work with the raw orientation of the TIFFs. The source window is `predictions/w040-letters`. For the target, reproduce [the authors' resampling](https://github.com/daviddemeij/pherc0306b-partial-letters-w040/blob/9aee0e66f3d7c437329104ec961623c4f0d181a5/code/render_w040.py) by passing the two supplied near-unit scale values as the **pitch** to `materialize`. Then interpolate pixel centers. Omit render padding. Evaluate every supported center, including unmarked background.
2. Build a spatial index on the source's complete four-corner cells. Reject a cell if any edge exceeds twice its nominal pitch. Invert the bilinear surface locally by solving for zero tangent residual, taking the closest in-cell solution within six voxels. Require all four neighboring source score pixels. Keep the same support for all methods. No extrapolation across missing quads. This yields 1,763,234 comparisons from 2,741,770 target centers with geometry.
3. At each match, interpolate between source maps at the signed normal displacement, clamped to depths −4 through +2. Use the same spatial interpolation for the source depth-zero baseline, the authors' saved depth-pair map, each single fixed depth and a reversed-displacement control. Only the evaluator sees `predictions/rebuild-Wa_p002/readerv3_d+0.tif`.
4. **Primary test on the reading face.** Require both lower root mean square error on scores scaled to [0,1] and higher Pearson correlation with the independent surface's depth-zero prediction than carrying over depth zero. Report all controls including the strongest fixed depth. Also report Dice at a score of at least 0.5. No response threshold selects the comparison region.
5. Separately report absolute displacement at least two voxels, depth inside and outside the supplied range, and the reverse-layer maps. For local agreement count nonoverlapping 128 × 128 blocks anchored at the target origin with at least 4,096 comparisons and defined correlations for both primary methods. Pixels and blocks are correlated.

The preview changes which precomputed prediction we sample. It cannot account for new context, tilted slab orientation or changed resampling filters. A full rerender remains necessary for assessing a reading.

## Credit and terms

Credit the Vesuvius Challenge for PHerc. 306B, de Meij, Brown and Bazaka for the surfaces, controls and predictions, the Reader v3 authors, and the Socratic and ScrollFiesta developers. The [release data](https://github.com/daviddemeij/pherc0306b-partial-letters-w040/blob/9aee0e66f3d7c437329104ec961623c4f0d181a5/DATA_LICENSE.md) and derived measurements are [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). The original software here is MIT. No reading is inferred or distributed.
