# Follow a local sheet from a single XYZ point

A tracer supplies a scan, a point on one face and a crop size. The command estimates a connected sheet around that point, writes a VC3D TIFXYZ and renders a CT view. A registered M7 surface volume can help separate neighboring layers. Reader V4 is optional and runs after reconstruction.

[Read the exported stack with V3](read-one.md#read-a-saved-patch) · [Test three exported sheets](focus-rays.md) · [Transfer result and the four-voxel failure](ink-phase-results.md) · [Check for competing layers](ink-cycle.md) · [Reconstruction](ink_phase.py) · [CPU checks](test_phase.py) · [Panel experiment](ink_phase_testbed.py) · [Earlier three- and six-mark results](ink-slope-results.md)

## Open a patch from a VC3D scan URL

Copy the public scan URL and the Focus coordinates on the face you want to follow. This [runner](ink_phase_focus.py) downloads just the blocks around the point. No input mesh, prior label or local copy of the full volume is required.

For geometry only, install `numpy scipy tifffile numcodecs zarr opencv-python-headless`. For the **ink map**, use the [CPU installation](hunt-demo.md#install) and add `opencv-python-headless`. This example also requests a VC3D project. Use a new output directory.

```sh
python3 -m unittest recto.winding.test_phase_focus recto.winding.test_phase recto.winding.test_cycle
url='https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0841/volumes/20250821151531-9.366um-1.2m-113keV-masked.zarr'
python3 -m recto.winding.ink_phase_focus "$url" review-841 \
    --xyz '3533,4034,14849' --cache cache --fetch --stability --v4 --threads 1 --project
```

Open `ink.tif` alongside `surface.tif`. Check the 18 CT planes in `stack.tif` for nearby faces. Black pixels outside `valid.tif` are missing evidence. The score at pixel (2r, 2c) belongs to grid vertex (r, c). Inspect `patch.tifxyz` in the same scan, or follow [the VC3D instructions](ink-focus.md#edit-in-vc3d) with `review-841` as the source directory. Use a freshly created workspace for each experiment.

```sh
python3 -m recto.winding.ink_focus_view review-841 editable-841 --appimage "$app"
```

* Omit `--v4` to skip the 138 MB [Reader V4](https://huggingface.co/domenicor046/reader-v4) checkpoint and Villa source. Omit `--project` to skip the sparse CT copy. A project stores metadata and diagnostics in `focus.json`, otherwise in `patch.json`. Only the cached blocks in the sparse volume are real observations.
* Use `--plan` before running to estimate the CT footprint. It opens metadata only. For the 841 example the 448³ box uses 100 uncompressed blocks (200 MiB). The registered M7 field needs another 36 compressed blocks (15.31 MB). Remove `--fetch` to repeat offline with the same cache and a new output folder. Keep the network off for work with nonpublic data and use the local command below.
* This path supports the [public native CT format and working levels](ink-focus.md#other-regions-and-levels). The default M7 release is `20260413222639` at L0, with the **same CT acquisition ID**. An absent block or a different shape stops the run. A split warning is a reason to check another point, and [the stability check can miss a jump](ink-cycle.md).
* For CT alone, omit `--stability` and add `--ct-only`. This mode works on rolls without a matching M7 volume. The 211 example uses no neural model.

```sh
url='https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0211/volumes/20250821151803-9.362um-1.2m-113keV-masked.zarr'
python3 -m recto.winding.ink_phase_focus "$url" review-211 \
    --xyz '3440,3282,8928' --cache cache --fetch --project --ct-only --tiles 1 1 1
url='https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0009B/volumes/20250521125136-8.640um-1.2m-116keV-masked.zarr'
python3 -m recto.winding.ink_phase_focus "$url" review-9b \
    --xyz '4082,4194,7955' --cache cache --fetch --project --ct-only --v4 --threads 1
```

On PHerc. 211 this took 4.93 s with 27 cached CT blocks. Linux VC3D adbc99a opened one editable grid at the supplied XYZ, rendered the three intersection views, exported the same 13,192 valid vertices and reopened the project. On 841 the CPU run took 50 s for geometry, stack and project with cached data, and 117 s with Reader V4. The two 841 grids were byte-identical in XYZ. We also verified the output stacks, scores, TIFXYZ and CT block hashes from the 9B example and a 500P2 run at XYZ 1657,1929,5692 on acquisition 20250820143440. These are individual timings on shared machines.

## Run on local data

Use the [CPU setup](hunt-demo.md#install). Here is a smoke test with native **PHerc. 211** data. The working box for this example is just one 256³ crop. Its origin in Z,Y,X order is 8800,3154,3312. Input must use full scan coordinates. A crop reindexed from zero requires a correspondingly translated point and produces local coordinates.

```sh
python3 -m unittest recto.winding.test_phase
python3 -m recto.winding.ink_phase scan.zarr review-211 \
    --at 3440 3282 8928 --volume-id 20250821151803 --tiles 1 1 1
```

With a native M7 volume, a VC3D collection and the [Reader V4 setup](ink-first.md) use the following form.

```sh
python3 -m recto.winding.ink_phase scan.zarr review \
    --collection one-point.json --volume-id YOUR_SCAN_ID --m7 surface.zarr \
    --tiles 2 2 3 --v4 cache/reader-v4.pth --fetch-weights
```

* Both arrays are native uint8 Z,Y,X in NPY or Zarr. A group uses dataset 0. Check the same acquisition, origin, voxel size and orientation for M7. Equal shape alone is insufficient. Supply all chunks in the requested area. Missing chunks in sparse local stores can silently read as zero.
* Use a native X,Y,Z triple or a single [VC3D point](ink-tie.md#local-use). Tile counts follow **Z,Y,X**. An axis with n tiles spans 256 + 192 × (n − 1) native voxels. Default 2 × 2 × 2. Memory use grows with the box. Start small.
* Open `sheet.tifxyz` in the same volume. Review the sheet against the CT across the whole patch. `surface.tif` is one CT plane. `valid.tif` identifies where the full readout is supported. `ink.tif`, if requested, is a score. The original point and correction diagnostics are in `sheet.json`.
* The 211 example above used all 27 underlying raw blocks and gave 13,192 vertices, 12,957 complete quads, one component and 0.000153 voxel error at the mark. That verifies IO and anchoring only.

## How it chooses a layer

1. Build the [one-mark depth coordinate](ink-tie.md) with the CT tensor [slope correction](ink-slope.md). Sample profiles at four-voxel pitch in a band of ±48 native voxels. Nothing from the reference sheet except the simulated mark is used in this fit.
2. With M7, estimate the strongest local ridge close to the click. Compare it to the result of integrating wrapped phase. Add an integer number of local layer periods to the **whole chart** at each of five scales. This changes which sheet the grid follows. Reuse the [profile transport](ribbon-ordinal.md) after those five decisions.
3. Without M7, correct the tilt of the initial curved grid. A two-variable fit maximizes coherent contrast across the nearby profiles. It uses cubic interpolation, a 48-voxel lateral window and successive depth windows of 16, 8 and 6 voxels. A local CT peak sets the remaining offset.
4. Pin the click locally. Remove unsupported sites and jumps and keep the component containing the click. The result is a single height graph. A tear, branch switch, fold-back or displaced mark can invalidate a large region despite an excellent fit at the click.

The two mechanisms are different. On the **development** panel for 500P2, raw CT tilt scored only about 19.5% within four voxels. The M7 variant reached 81.5%. On 9B the CT-only result reached 89.2%. We chose the procedures after seeing the geometric errors on those two panels. The two numbers are not a general success rate.

## Locked transfer and comparison

**PHerc. 841 is withheld from development of this correction.** This panel was used in earlier experiments with other methods. Only this particular transfer is new. These are exploratory tests against published annotations, with possible upstream model overlap. No previously unknown writing is being identified.

Use every location in the [same three panels](ink-span.md#three-panel-comparison), the same 36 native CT cubes and the first mark from [the nested sequence](ink_tie_testbed.py). The mark is the labelled site nearest the centroid of the evaluated sites, selected without identity or ink class. The test inherits the prescribed crop layout and an exact point on the published surface. The spatial distribution of known sites influences that point and layout. This is a local extraction test with simulated guidance.

Use the official M7 L0 release 20260413222639 at threshold 0.2 whenever it is available for that acquisition. The primary method uses **M7 on 500P2 and 841**, and **CT alone on 9B**. 9B's M7 L2 product is from a different acquisition. Report the CT variant on all panels. Never select by test score. The one-mark Ink Slope control has exactly the same CT, point and initial grid. The extra M7 input is a model prediction derived from the scan.

* On 841 require higher coverage of labelled ink within four voxels, larger connected area of complete reference quads within four and higher adjusted average precision from [Reader V4](ink-tie.md#three-panel-test) than the one-mark control. Any failed fit counts as zero.
* For a practical reduction in clicks, require all three equal-panel means to beat the published **three-mark** Ink Slope result as well. Show six marks for context. Reached AP gives partial credit for positive coverage. Report coverage over all sites, missing or more than eight voxels away, and sites at least 64 voxels from the mark separately.
* Also rerun the entire geometry from marks moved by −4, −2, +2 and +4 voxels along each chart's fixed depth axis. Report every displacement. This is a sensitivity test at a single lateral position. It cannot replace independent tracers or independent click locations.

```sh
python3 -m recto.winding.ink_phase_testbed --fetch cache --out scores \
    --v4 cache/reader-v4.pth --threads 2 --jitter
```

Use `--offline cache` after populating the cache. Add `--panel PHerc0841` for one panel or `--export` to retain local TIFXYZs. A missing M7 block causes an error. Cached geometry features can be reused on identical CT blocks. Installation also needs numcodecs. No fitting of reader weights is performed.

Data and measurements follow [Vesuvius Challenge CC BY-NC 4.0](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/LICENSE.txt). Credits to [Angelotti et al. and the Vesuvius Challenge](https://scrollprize.org/data#how-to-cite), the M7 team, [HTC682 for the panels](https://github.com/HTC682/ink-in-3d/tree/e6c80d47f83d19d056ad8aad7da31a146c3afa03) and [Domenico Russo for Reader V4](https://huggingface.co/domenicor046/reader-v4). The labels can include [model-assisted refinement](https://github.com/ScrollPrize/villa/issues/3057). This release contains our MIT code and numerical measurements only.
