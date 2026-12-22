# Carry sheets through a whole block, without an axis

Give this tool the output of a surface network over a block of a scroll. It returns two things for every winding in the block, with no umbilicus, no centre, no seed and no mesh:

- **VC3D surfaces**, one per sheet, already flattened.
- **Relative windings for the [spiral fit](https://github.com/ScrollPrize/villa/tree/main/spiral-fitting)**: chains of points that say how many windings lie between them, each step with a trust from 0 to 1.

**Two regions of PHerc. 139 that we had not looked at, one run each.** Both are from the v2.0.0 release of [atlas-phase-unwrap](https://github.com/stephen-side/atlas-phase-unwrap/releases/tag/v2.0.0), whose network we use. The reference is the 37 public windings of the scroll. The solver and the scoring code were fixed first.

| Region | Surfaces | Right sheet | Wrong sheet | Largest piece | Two points joined |
|---|---|---:|---:|---:|---:|
| mega2, 81,696 points | atlas release | 76.8% | **1.2%** | 33.7% | 19.4% |
| | HerculeX, same network output | 89.7% | 2.3% | 82.0% | 72.1% |
| | **this tool** | **91.2%** | 2.3% | **89.1%** | **81.9%** |
| mega1, 94,270 points | atlas release | 77.2% | **3.2%** | 38.5% | 22.1% |
| | HerculeX, same network output | 87.8% | 4.0% | 77.5% | 63.8% |
| | **this tool** | **88.7%** | 4.0% | **85.6%** | **75.0%** |

- *Right sheet*: reference points within 4 voxels of a surface that is on the right winding there.
- *Wrong sheet*: of the points within 4 voxels of a surface, those where it is on another winding. Shorter pieces make this smaller.
- *Largest piece*: share of a winding held by its largest connected piece, on average.
- *Two points joined*: take two points of the same winding. How often are both right and on one connected piece?

Points closer than 6 voxels to another winding are left out, because the reference itself can be on either sheet there. [All scores, development regions and what to know before trusting them](RESULTS.md). On PHerc. 500P2, a development scroll, HerculeX is closer to the reference than this tool, and it is about four times faster.

## Winding constraints

The spiral fit unrolls a scroll as a whole. It needs to know which points lie on one winding and how many windings lie between others, and its authors [ask for a precise automatic source](https://scrollprize.org/open_problems/winding_annotations) of such marks. `relative_windings.json` holds them in the format of VC3D point collections, and the surfaces serve as same-winding patches. The object-store ingest of the spiral fit reads both without changes. **We have not yet shown that they improve a fit.** That test is under way.

The trust of a step is a logistic fit on two development regions, PHerc. 500P2 and the crown of PHerc. 139. Fitted on one of the two scrolls it also holds on the other. With everything locked we read mega1 and mega2 once and compared 825,190 steps with the public winding numbers. 81% of them had a trust of 0.95 or more. The plain rule beside it takes every next crest for the next winding:

| Steps that match the public numbers | mega1 | mega2 | mega1, known gaps left out | mega2, known gaps left out |
|---|---:|---:|---:|---:|
| every next crest | 90.3% | 92.7% | 92.5% | 97.1% |
| **trust 0.95 or more** | **95.8%** | **94.4%** | **98.5%** | **99.2%** |

The known gaps are pairs of public windings that coincide or skip a number. Many of the remaining disagreements are not ours either. We drew 104 of them from four regions together with 72 places where both agree, hid which was which, and let three AI agents count the sheets on the raw scan. In 97 of the 104 they counted one sheet, as we do. [Details and what this check cannot show](RESULTS.md#winding-constraints).

## Run it

Linux, Python 3.10 or later and a C++17 compiler. No GPU. From the root of this checkout:

```sh
pip install numpy scipy tifffile
python -m unittest recto.axisfree.test_axisfree
python -m recto.axisfree out field/*.npz --microns 9.362
```

Open `out/*.tifxyz` in VC3D on the level-zero scan. `out/relative_windings.json` holds the winding constraints; `--trusted` sets how sure a step has to be. `sheets.json` lists area, turns, stretch and winding number, largest sheet first. Numbers count the sheets from an arbitrary start; `winding_share` says how much of a sheet agrees with its number. Each surface also carries `quality.tif`, 0 to 1, one value per vertex: how well the patch under it is tied to its neighbours and how clearly the network sees its written side.

The input is one or more `.npz` tiles, overlapping or not:

| Array | Meaning |
|---|---|
| `origin_zyx` | native voxel of the first element |
| `crest` | uint8, probability of the recto surface × 255 |
| `s_recto` | uint8, signed distance to the recto surface, (value − 128) / 25 voxels |

`ct4`, the CT averaged over 4 × 4 × 4 voxels, is optional. With it, sheets that lie in air are left out.

To get tiles from a raw scan, install [atlas-phase-unwrap](https://github.com/stephen-side/atlas-phase-unwrap) as its authors describe and point the command at a box of any OME-Zarr scan with voxels near 9.4 µm. It downloads the weights once.

```sh
git clone --depth 1 --filter=blob:none --sparse https://github.com/ScrollPrize/villa.git villa
git -C villa sparse-checkout set dinovol
export DINOVOL_PATH=$PWD/villa/dinovol
pip install torch safetensors huggingface-hub httpx numcodecs zarr einops timm
pip install --no-deps git+https://github.com/stephen-side/atlas-phase-unwrap.git@6082f4f13c2c7aee7c3f3815cb5cfb3a5e6c1b48

python -m recto.axisfree.atlas_field field/a.npz \
  --volume https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0139/volumes/20250728140407-9.362um-1.2m-113keV-masked.zarr \
  --box 6400 4160 2560 6768 4448 3904
```

The box is Z0 Y0 X0 Z1 Y1 X1. This one takes about 15 minutes on four CPU cores. Split larger regions into boxes that share 32 voxels and give all of them to the tool.

## How it works

1. **Patches.** The crest above 0.4 is thinned to its medial surface and cut into patches about eight voxels wide. The sign of `s_recto` turns every normal toward the written side.
2. **Links.** Patches that touch attract each other, less when they are not coplanar. Patches at the rim of a hole also link across gaps of up to 32 voxels when they lie in one plane. A link loses weight when the distance to the sheets in front and behind changes suddenly, which is what happens when a trace jumps to its neighbour.
3. **Conflicts.** From every patch we walk along the normal through up to six facing sheets. Two patches met this way belong to one sheet only if that sheet has turned in between. We add up the rotation of the normal along the walk and forbid a join at that relative turn. This replaces the axis: a spiral can close on itself after 360°, and two neighbours in a flat stack never can.
4. **Joining.** Links and conflicts are contracted greedily, strongest first. Every pair of pieces keeps separate sums for each relative turn. Slabs of 192 slices are solved on their own up to the clear joins, then all pieces of all slabs are joined together.
5. **Flattening.** Every sheet is unrolled by least squares on its links, first the angle of the vertical, then the positions, with a few rounds of rigid correction. The grid follows the patches and stops 20 voxels after the last one, along the tangent plane. Folded cells and crossings are dropped.

Nothing is fitted to the scroll at hand. All constants are in the code. They were chosen on PHerc. 500P2, z 4992 to 5951, and checked on the crown region of PHerc. 139. Sixteen variations of the main ones changed no score by more than one point.

## Limits

- A sheet can come out in several pieces, and two sheets can come out as one. The table says how often. Nothing marks these places yet; compare a long surface with its neighbours in `sheets.json` before trusting it.
- Where two sheets are pressed so hard that the network sees one crest, one of them is missing and the other can jump. Follow `quality.tif` there and look at the scan.
- Surfaces go on for 20 voxels past the last patch, along its plane. About 3% of the area on PHerc. 139 has no evidence of its own. `python -m recto.axisfree.support out field/*.npz` marks it.
- `z` has to run roughly along the scroll, within about 40°. The tool needs no centre line, but it counts turns about z.
- The tool unrolls whatever the network marks as a sheet. Container walls and mask edges can come out as surfaces. `ct4` removes those in air, not those in solid material.
- The written side comes from the network. On a slab of PHerc. 500P2 it agreed with the winding order on 95% of the vertices.
- Tested on scans with 9.4 µm voxels only. Rescale others to this size first.
- A slab over a full cross-section of 13 million voxels per slice needs about 8 GB of memory.

## Credits

The surface network is [atlas-phase-unwrap](https://github.com/stephen-side/atlas-phase-unwrap/tree/6082f4f13c2c7aee7c3f3815cb5cfb3a5e6c1b48) by stephen-side, MIT, built on the DINOvol backbone of the Vesuvius Challenge team. We use its crest and signed distance as they are and replace its tracing and stitching. [HerculeX](https://github.com/adambetka2/HerculeX/tree/d1d5c6cf2c4ebc9788efed03323bdba34d4bea52) by adambetka2 traces sheets from the same evidence with its own method; we only compare with it. CT and reference meshes come from the Vesuvius Challenge open data.
