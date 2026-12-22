# Follow one sheet across overlapping CT crops

**Ink Span** makes one editable TIFXYZ review surface over a box larger than one 256³ crop. Start from a single mark on the sheet you want, or let the [raw CT reader](ink-panels.md) propose a depth using evidence from all the tiles. You can also read the resulting surface with [Reader V4](ink-first.md). This is a downstream unwrapping experiment. Its surface fit and optional second reader use neighboring crops.

[Trace through several VC3D marks](ink-tie.md) · [Implementation](ink_span.py) · [Test on two overlapping views](test_span.py) · [Panel evaluation](ink_span_testbed.py) · [Comparison plan](#three-panel-comparison)

[Three-panel results, including the automatic selection failures](ink-span-results.md)

## Local use

Use the [Ink Hunt CPU setup](hunt-demo.md#install) from the repository root. Start small. These example coordinates show the format. Replace the filename, starting corner and mark with those from your scan.

```sh
python3 -m unittest recto.winding.test_span
python3 -m recto.winding.ink_span scan.zarr example \
    --start-zyx 0 0 0 --tiles-zyx 2 1 2 --point-xyz 224 128 224
```

- Supply a local level-zero uint8 ZYX array in NPY or Zarr format. The starting corner and **tile counts** follow array order. The **surface mark** uses native X,Y,Z as in VC3D. A 2 × 1 × 2 run reads four 256³ tiles at 192-voxel pitch, covering 448 × 256 × 448 voxels. All crops must be present. Keep the mark away from the boundary. Give a new output directory each time.
- The one-mark route needs no weights. For the automatic route replace `--point-xyz 224 128 224` with `--weights cache/argus-v3.pth`. Add `--fp32` on CPUs without fast bfloat16. For either route add `--v4 cache/reader-v4.pth` to read the finished surface. Use `--fetch-weights` for the first weight downloads. Supply `--volume-id ID` to record the original volume.
- Open `span.tifxyz` over the scan in VC3D. Check the original CT at the edges, seams and ambiguous layers. The surface grid has two-voxel pitch. `surface.tif` is one raw CT plane offset by half a voxel along the computed normal. `valid.tif` masks supported pixels in the images. Optional `ink.tif` is a float32 model response on the same grid. Pixel (2r, 2c) corresponds to TIFXYZ vertex (r, c). Mesh area in `span.json` is in squared voxels.
- Use bounded boxes. Memory grows with the enclosing volume and projected face area. A larger run may be more tractable as several overlapping local fits.

## Method

The standalone Ink Hunt ranks sheets in each cube. Even high-scoring crops can select different sheets. Here the local CT tensors vote on a common projection axis. We orient the local normals in that frame, combine them with a taper across the 64-voxel overlaps, then fit a single depth field at eight-voxel pitch. A cosine solve alternates with bounded changes in normal spacing.

For an automatic proposal, convert the per-crop Argus v3 evidence to this common coordinate. Weight by squared ink response and edge taper. Smooth the one-dimensional histogram with a three-voxel Gaussian and take its strongest peak. For the one-mark method, take the depth at the mark and correct any small interpolation residual at that site.

Each view ray intersects a single predicted level. Exclude unsupported roots, steep jumps and cells without a CT margin. Retain the largest component of complete quads for an automatic result or the component containing the mark. When the evidence comes from an irregular tile set, the integration boundary uses the closest normal in uncovered locations. No synthetic scan intensities or predictions are added. Render the surface from native intensities in whichever overlapping crop provides the most clearance. Read from both sides with V4, using 256-pixel interiors with up to 64 pixels of context.

The projection cannot represent layers that double back. A single connected mesh can drift to the next turn. Automatic selection may legitimately find ink other than that on the scored sheet. These are review surfaces. The reader scores do not validate a transcription.

## Three-panel comparison

This plan fixes the new comparison **before measuring Ink Span on these panels**. We know the earlier [HTC682 results](ink-panels-results.md) and have seen interim independent-tile results, including the difficulty of selecting the designated sheet. We also used synthetic CT and sections of the PHerc. 211 development strip for testing. The panels are reused evidence.

1. Use all 36 [Ink First](ink-first.md) tiles and exactly the same 522,481 eligible reference sites across PHerc. 9B, 500P2 and 841. Tile selection uses the published coverage and positions. The automatic fit sees only the chosen tile origins, raw CT and the fixed Argus v3 score lattices. The one-mark fit and its plane control additionally receive the eligible XYZ point nearest the centroid of those positions. No ink label selects the point.
2. **Automatic test.** Compare one common automatic mesh per panel to the independent per-tile first choices. Require a larger equal-panel mean of average precision times fraction of ink reached at four voxels than both Vote and Agreement, with improvement over Vote on at least two panels. Include all earlier methods and all panels, even with no matches.
3. **One-mark test.** Compare one common CT fit against a plane through the same mark perpendicular to the shared axis. Require greater correctly covered connected reference area within four voxels and greater ink recall, both averaged over panels, with a larger connected area on at least two panels. The extra point distinguishes this test from automatic inference.
4. Use the same triangular point correspondence, valid support, [ranking with missed positives](ink-first.md) and two-, four- and eight-voxel thresholds. A failed mesh gets zero credit. A correctly covered reference quad needs all four corners within threshold. Sum its two triangle areas using the published 3D coordinates. Use edge connectivity of these quads to measure the largest patch in mm². Also report how many adjacent reference-cell pairs divided between two tile interiors have **both** endpoints within threshold. This measures coverage across tile boundaries. It does not certify physical continuity or a lack of jumps. For independent choices this gives credit even if two separate meshes never meet.
5. The automatic and marked fits use one common surface per panel. Independent controls use one surface per crop. Their second readings differ in normalization and context. This tests complete workflows. We have no measured annotation-time reduction.

## Reproduce the comparison

Follow the [Ink First setup](ink-first.md). Keep the CPU mode fixed for the full run. Use the folders below for this comparison only. The first command saves the control results and score fields for reuse.

```sh
python3 -m recto.winding.ink_first first --fetch cache \
    --weights cache/argus-v3.pth --v4 cache/reader-v4.pth --ridges --save-scores
python3 -m recto.winding.ink_span_testbed first/crops-ridges span-trial \
    --offline cache --v4 cache/reader-v4.pth --export
```

For float32 add `--fp32` to the first command and use `first/crops-ridges-fp32` for the second. Both commands support `--only PHerc0841` for one panel. Add `--limit 3` to process at most three new tiles per call to the first command. The second caches per-tile geometry and each complete readout. Use a fresh output directory if inputs or code change.

[Angelotti et al., *Vesuvius Challenge – CT Scans of Herculaneum Papyri*](https://scrollprize.org/data#how-to-cite), the labeling teams and [HTC682](https://github.com/HTC682/ink-in-3d/blob/e6c80d47f83d19d056ad8aad7da31a146c3afa03/SOURCES.md) supply the CT, reference surfaces and labels. The labels can include model-assisted refinement. See the [open question on provenance](https://github.com/ScrollPrize/villa/issues/3057). We use [Argus v3](https://huggingface.co/ruiconte/argus-v3) and [Reader V4](https://huggingface.co/domenicor046/reader-v4) with Villa. Code is MIT. Derived data and measurements are [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). See [data sources](../../DATA_SOURCES.md).
