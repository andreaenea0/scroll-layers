# From a single click to an editable grid in a few CPU seconds

Choose an unmistakable face of a sheet in a CT slice. Copy its **native XYZ**. The [command](ribbon_focus.py) estimates its orientation, follows the surrounding layers and writes a TIFXYZ. The working grid spans 1,024 by 768 native voxels, or about **9.6 by 7.2 mm** at 9.362 µm. Some of it may fall on a different sheet. Inspect it in XY before growing or joining a segment.

## Try it on PHerc. 846B

From a repository checkout install NumPy, SciPy, tifffile and opencv-python-headless. No model weights or GPU are needed. The public scan must have a uint8 quarter-resolution Zarr level 2 with 128³ chunks. Install numcodecs as well for Blosc-Zstd volumes. The method assumes isotropic CT close to 9 µm, scroll axis near Z and a visible density step under the mark.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
scan=https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0846B/volumes/20250804142305-9.362um-1.2m-113keV-masked.zarr
python3 -m recto.winding.ribbon_focus "$scan" first --xyz 3669 3363 6654 --cache cache --fetch
python3 -m recto.winding.ribbon_focus "$scan" second --xyz 3585 3688 4351 --cache cache --fetch
```

Open `sheet.tifxyz` in the output directory using the matching full-resolution acquisition. Replace the URL and the three coordinates for a new click. The URL can end at the Zarr group or at `/0`. Use a new output directory each time. Omit `--fetch` to require an existing cache.

We checked both examples offline against the public CT blocks and read back the exported coordinates. On one CPU thread after staging, fitting took 2.32 and 3.08 seconds. The examples used 18 and 36 blocks (36 and 72 MiB decoded). Both grids passed exactly through the mark. Of 49,601 locations, 46,821 and 46,471 passed the storage and seam checks. These are counts of proposed positions, so they give no estimate of accuracy or new surface area.

## How to inspect it

1. Check that the mark sits on the intended edge. Look at several neighboring Z positions. Verify the same face through each close approach. The estimate can drift even if the surface looks smooth.
2. Check gaps. Entries set to −1 either lie along a possible fracture or lack a final 104-voxel search margin in the local CT field along the estimated transverse normal. The fixed grid is a single height field. It cannot turn back on itself in depth.
3. See `sheet.tifxyz/trace.json` for the transverse gradient tensor strength, local edge contrast, proposed fracture columns and acquired CT digest. These are diagnostics. They have no calibrated probability interpretation. `fit.npz` contains both the initial transport and final heights as well as a validity mask.

A Gaussian-weighted CT gradient tensor supplies an XY normal. The measured edge contrast near the click chooses its sign. The [one-mark solver](ribbon-click.md) estimates displacement from nearby layers. If the [fracture detector](ribbon-fault.md) fires, the procedure uses the additional moving-normal fit and flags the seam. Otherwise it keeps the original estimate. The two example coordinates were chosen using the public mesh. Neither the mesh nor the previous chart orientation enters the fit.

## Transfer decision for PHerc. 211

We fixed the [comparison](ribbon_211.py) after seeing the geometry of this strip, the earlier [Loupe results](loupe-211.md), the counts below and the 846B demonstration. This precedes running Ribbon Focus on the 211 CT. The first eight points reuse the click locations from the Loupe study. Add a second section 240 voxels away. This is a new algorithm on a familiar surface. There is substantial overlap between neighborhoods.

- Use the published 20261028201525 mesh on the 20250821151803 scan. Extract the same 105 sections and the same column sampling as in [the reference loader](folio_211.py). Round one native mark in each of columns 120, 330, 490, 700, 780, 940, 1120 and 1300 at Z 8928, then Z 8688. Only the integer triples are available to the estimator.
- For each mark include all finite reference points within **384 native voxels** and at most 132 column steps away. Keep all repeated observations. This gives 152,869 observations at the first section and 150,808 at the second. Report the subset farther than 192 native voxels separately. At radius 160 and at most 60 columns away the first group recovers the 34,505 Loupe observations.
- Compare against a tangent plane and the original [one-mark graph](ribbon_graph.py) with the exact same camera. Measure distance to the triangles of the 16 nearest retained cells by centroid, splitting each cell on the top-left to bottom-right diagonal. This is an upper bound on nearest surface distance. Count missing local support as a miss, including the review mask on our output. Show absolute depth accuracy along the camera normal too. The controls retain the full grid.
- Require **each group** to reach 60% within four native voxels, improve by at least 20 percentage points over its tangent plane, beat the original graph at six of eight sites and improve over that graph beyond 192. Keep all failures. Coverage of the known surface cannot rule out spurious additional area or a transfer to the wrong wrap.

### Replay

Obtain the three [verified PHerc. 211 mesh files](loupe-211.md#how-to-measure) in a directory named `mesh`. The middle command reads only the marks and the public scan.

```sh
python3 -m recto.winding.ribbon_211 marks mesh marks.json
python3 -m recto.winding.ribbon_211 trace marks.json fits cache --fetch
python3 -m recto.winding.ribbon_211 score mesh fits
```

## PHerc. 211 results

**The one-click proposal missed the [two-group test](https://github.com/andreaenea0/scroll-layers/blob/69ff16104af84cca37bfe08f261d3f0106bea9f3/recto/winding/ribbon-focus.md) on both sections.** It beat a tangent plane at 16 of 16 clicks. Against the original CT graph it won at four of eight clicks in each section, short of the six required. The first section lost coverage and the second gained it. Neither reached 60%. [All sixteen measurements](ribbon-211.json).

| Native Z | Method | Within four | Within four near click | Within four beyond 192 | Within four along camera normal |
|---|---|---:|---:|---:|---:|
| 8928 | Tangent | 11.64% | 30.16% | 5.51% | 11.64% |
| 8928 | Original graph | 55.41% | 71.29% | 51.59% | 54.40% |
| 8928 | Ribbon Focus | 51.57% | 72.33% | 45.79% | 50.52% |
| 8688 | Tangent | 10.60% | 28.02% | 5.85% | 10.60% |
| 8688 | Original graph | 33.65% | 43.82% | 32.27% | 32.30% |
| 8688 | Ribbon Focus | 37.63% | 41.45% | 38.79% | 35.70% |

The proposal covered 78,828 of 152,869 observations at the first section and 56,742 of 150,808 at the second. Its worst click covered only 9.2%. The graph and the automatic local frame can each choose a neighboring wrap. A smooth grid and a small error at the click are insufficient to accept the rest of the sheet. Use this as a tracing proposal and check the route through the CT.

[Attribution](ribbon-846b.md) to Angelotti et al., the Vesuvius Challenge contributors, David de Meij and the PHerc. 211 tracers. Public scans and measurements [CC BY-NC 4.0](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/LICENSE.txt). Original code MIT.
