# Carry sheets through a whole block, without an axis

Give this tool the output of a surface network over a block of a scroll. It follows the sheets through the whole block, with no umbilicus, no centre, no seed and no mesh, and returns:

- **VC3D surfaces**, one per sheet, already flattened.
- **Constraints for the [spiral fit](https://github.com/ScrollPrize/villa/tree/main/spiral-fitting)**, of the two kinds that people draw by hand: chains of points that say how many windings lie between them, each step with a trust from 0 to 1, and lines that follow one sheet round the scroll.

**Two regions of PHerc. 139 that we had kept aside.** Both are from the v2.0.0 release of [atlas-phase-unwrap](https://github.com/stephen-side/atlas-phase-unwrap/releases/tag/v2.0.0), whose network we use. The reference is the 37 public windings of the scroll. The solver was fixed before either was scored. mega2 was then scored twice, because the scoring code changed in between.

| Region | Surfaces | Right sheet | Wrong sheet | Largest piece | Two points joined |
|---|---|---:|---:|---:|---:|
| mega2, 81,696 points | atlas release | 76.8% | **1.2%** | 33.7% | 19.4% |
| | HerculeX, same network output | 89.7% | 2.3% | 82.0% | 72.1% |
| | **this tool** | **91.2%** | 2.3% | **89.1%** | **81.9%** |
| mega1, 94,270 points | atlas release | 77.2% | **3.2%** | 38.5% | 22.1% |
| | HerculeX, same network output | 87.8% | 4.0% | 77.5% | 63.8% |
| | **this tool** | 88.7% | 4.0% | **85.6%** | **75.0%** |

- *Right sheet*: reference points within 4 voxels of a surface that is on the right winding there. Every connected piece gets the winding number that suits the reference best, for all three tools, so this says that a piece stays on its winding. The small lead on mega1 comes from the border of 20 voxels that we add.
- *Wrong sheet*: of the points within 4 voxels of a surface, those where it is on another winding. Shorter pieces make this smaller.
- *Largest piece*: share of a winding held by its largest connected piece, on average.
- *Two points joined*: take two points of the same winding. How often are both right and on one connected piece?

Points closer than 6 voxels to another winding are left out, because the reference itself can be on either sheet there. [All scores, development regions and what to know before trusting them](RESULTS.md). On PHerc. 500P2, a development scroll, HerculeX is closer to the reference than this tool, and it is about four times faster.

## Winding constraints

The spiral fit unrolls a scroll as a whole. It needs to know which points lie on one winding and how many windings lie between others, and its authors [ask for a precise automatic source](https://scrollprize.org/open_problems/winding_annotations) of such marks. The tool writes three files in the format of VC3D point collections:

| File | What it says |
|---|---|
| `relative_windings.json` | Chains across three sheets or more. `wind_a` rises by one with every sheet outward. The trust of every step is in the metadata |
| `same_winding.json` | Lines along the sheets, a point every 40 voxels. No `wind_a`: all points of a line lie on one sheet |
| `check_by_eye.json` | Single steps with a trust from 0.5 to 0.95, least sure first, for a person. Not for the fit |

`vc_object_ingest` of the spiral fit reads them:

```sh
vc_object_ingest --db scroll.vcobj --author NAME --derive-uuids $(uuidgen) --volume-uuid SCAN --scale-factor 1 \
  --point-collections out/relative_windings.json --point-collections out/same_winding.json
```

SCAN is the volume id in `metadata.json` of the scan. The scale factor is 1 because every position is in voxels of level zero. The lines are meant for a store that has patches from elsewhere, which they tie together. If you add our surfaces (`--surface out`) instead, leave the lines out: each would only lie on its own surface. Give the files ending in `_sure` [below](#surer-marks) in place of the others, never beside them. The outward sense of the scroll goes into `spiral_outward_sense` of the fit. If it is wrong the fit runs all the same and meets none of the chains.

We tried the format on the made-up roll of `recto.axisfree.sample`: after 150 steps with no other data the fit of the organizers reports 48 of 48 chains and 1,482 of 1,482 points as satisfied, and no chain with the wrong sense.

The fitter thins points that touch no patch to one every 16 voxels (`pcl_unattached_pcl_min_point_spacing`). At 9.4 µm many sheets are closer, and a value near 6 keeps them.

The fit itself still needs an umbilicus. Where the network swaps the two sides of a small sheet, a chain runs the wrong way, and that umbilicus shows it. This command drops every chain that ends nearer to the umbilicus than it starts. It also joins the files of several boxes and numbers their points anew, because the ingest refuses two collections that share a number:

```sh
python -m recto.axisfree.merge merged sample_out --umbilicus sample/umbilicus.json
```

It takes any number of output folders. If the umbilicus was drawn on level 2 of the scan, add `--umbilicus-scale 4`, the side of its voxels in voxels of level zero.

**They improve the organizers' fit of PHerc. 332.** Added to the organizers' own recipe on 3,100 slices of the scroll, they raise the share of hand-traced points placed within a quarter of a winding from 44.8% to 53.3% (mean of two seeds; the organizers' promotion rule passes, and each of the 51 traced lines is fitted better). The absolute winding number stays wrong on most points of held-out fibres (86 to 95%, every fibre weighted the same), and the figure is for the whole change: a control for the smaller weight of the automatic fibres is still to run. [Table, limits and the constraint files](pherc332/PHERC332.md).

The trust of a step is a logistic fit on two development regions, PHerc. 500P2 and the crown of PHerc. 139. With everything locked we read mega1 and mega2 once and compared 825,190 steps with the public winding numbers. Two plain rules stand beside it. One takes every next crest for the next winding, the other only if its sheet faces the same way. We added the second after that reading:

| Steps that match the public numbers | steps kept | mega1 | mega2 | mega1, known gaps left out | mega2, known gaps left out |
|---|---:|---:|---:|---:|---:|
| every next crest | all | 90.3% | 92.7% | 92.5% | 97.1% |
| every next crest that faces the same way | 97% | 93.9% | 93.6% | 96.4% | 98.1% |
| **trust 0.95 or more** | 81% | **95.8%** | **94.4%** | **98.5%** | **99.2%** |

The known gaps are pairs of public windings that coincide or skip a number.

**Counting on is where the trust pays.** A single step can only be judged where both its ends lie on a public winding. A sheet that we count and the public numbers do not have goes unseen. So we also started at a public winding, went some steps outward and compared the number there:

| Steps in a row that match the public numbers, known gaps left out | mega1: 1 | 2 | 3 | 5 | mega2: 1 | 2 | 3 | 5 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| every next crest that faces the same way | 98.4% | 84.1% | 74.8% | 64.0% | 99.2% | 93.5% | 89.2% | 83.3% |
| **trust 0.95 or more** | **99.3%** | **93.8%** | **90.5%** | **89.7%** | **99.7%** | **99.5%** | **99.6%** | **99.4%** |

This was added later, on the same output. The price is reach: three trusted steps in a row start from 34% of the places on mega1 and 63% on mega2 where the plain rule has them. Most of what is left on mega1 is one more gap in the public numbers, a sheet between windings 39 and 40 that carries no number. Without it three steps are right in 96.8%. [How we know](RESULTS.md#a-sheet-without-a-number).

**Who is right where we disagree?** Where a single step and the public numbers disagree, the fault is often not ours. We drew 104 such places from four regions, two of them our development regions, at least 18 of them on the known gaps, together with 72 places where both agree, hid which was which, and let three AI agents count the sheets on the raw scan. In 97 of the 104 they counted one sheet, as we do. In the opposite case, where we count one sheet more than the public numbers, they sided with us in 31 of 50. [Details and what this check cannot show](RESULTS.md#winding-constraints).

Two points of one line, up to 500 voxels (5 mm) apart, lie on the same public winding in 97 to 99% of the cases on these regions, and in 95 to 96% between 500 and 1,000. Beyond that it is 95% on mega1 and 84% on mega2, where two public windings coincide.

### Surer marks

With `--sure` the tool also writes `same_winding_sure.json` and `relative_windings_sure.json`. It looks for places where a sheet may jump to its neighbour: narrow necks, a weak crest, contact with other sheets. Lines are cut there and steps left out. We fixed the rule on the two development regions and then read mega1 and mega2 once:

| Two points of one line, more than 200 voxels apart, on the same public winding | mega1 | mega2 |
|---|---:|---:|
| `same_winding.json` | 96.2% | 96.3% |
| **`same_winding_sure.json`** | **99.4%** | **98.5%** |
| points kept | 66% | 80% |

For the steps the gain is small. Of the trusted steps 87% and 93% stay, and without the known gaps the wrong ones fall from 1.5% to 0.9% on mega1 and from 0.7% to 0.5% on mega2. With the gaps counted we cannot tell the two files apart. [All numbers](RESULTS.md#surer-lines-and-steps).

**A second opinion from the scan.** From one sheet to the next lies the papyrus of one winding, however wide the air between them is. If the network has missed a sheet, it is twice as much. With `--weigh` the tool measures the density of the scan along every trusted step, compares it with the steps 100 to 300 voxels away and leaves out those that hold too much for one winding. The surface network gives only the two ends of the step. Every tile needs `ct4`. Of the steps that the public numbers confirm it takes away 8 to 11%, and of pairs of steps, which hold two windings, it recognizes 88 to 93%. The rule was fixed on the crown region and read once on mega1 and mega2:

| | mega1 | mega2 |
|---|---:|---:|
| we count one winding, the public numbers more: places that hold two sheets or more | 0% of 2,571 | 17% of 4,405 |
| we count two, the public numbers one: places that hold two sheets | 97% of 1,216 | 100% of 101 |

So where the count and the public numbers part, the papyrus mostly sides with the count. These shares are estimates from the two error rates. [Details](RESULTS.md#weighing-the-papyrus).

### Counts over many windings, as rays

A chain ends at the first step that is not trusted. A sheet does not. With `--long` the tool also counts over 3 to 15 windings: where a step is doubtful, the count goes on from another place of the same sheet, at most 200 voxels away. Two points of such a pair need not lie on one ray. This command writes the pairs of all boxes as the ray store that `fit_spiral.py` reads (`input_use_winding_inference`), so the fit needs neither a winding network nor an earlier fit to place its rays:

```sh
python -m recto.axisfree.rays store out_1 out_2 --umbilicus umbilicus.json --scale 4
```

`--scale` is the side of a voxel of the volume you fit on in voxels of level zero, 4 for level 2. With its default settings the fitter draws 128,000 pairs from such a store in every step, against 192 pairs on patches and 84 loose chains from point collections. For a short window it draws fewer of all of them.

| Pairs this many windings apart | mega1, patches with one | right | mega2, patches with one | right |
|---|---:|---:|---:|---:|
| 3, single chain at trust 0.95 | 19% | 89% | 35% | 99% |
| 3, with slides | **77%** | 87% | **91%** | 99% |
| 8, single chain at trust 0.95 | 2% | 89% | 7% | 99% |
| 8, with slides | **60%** | 88% | **79%** | 99% |

Known gaps are left out. We chose trust 0.98 and 200 voxels on the two development regions and then read mega1 and mega2. We had hoped for 95% on both. On mega1 no source gets there: the winding model below is right in 86 to 90% of such pairs. [Details](RESULTS.md#counts-over-many-windings).

The organizers have a [network that counts windings along a ray](https://huggingface.co/scrollprize/winding_model_9um). On the same rays through PHerc. 139, the scroll it was trained on, it is right as often as our trusted steps (95.2% and 95.5% on mega1, 99.3% and 99.8% on mega2) and says more: 2.2 times as many right points a ray on mega1, 1.4 times on mega2. We gave it the 2.4 µm scan, as its authors do. On PHerc. 500P2, which it has not seen, it is right in 74% of 147 points and we in 99% of 122. That comparison favours us twice: our trust was fitted on that scroll, and the network got the 9.4 µm scan there, not the 2.4 µm one it was made for. [The full comparison](RESULTS.md#beside-the-organizers-winding-model).

## Run it

Linux, Python 3.10 or later and a C++17 compiler. No GPU.

```sh
git clone --branch claude/axisfree-solver https://github.com/andreaenea0/scroll-layers.git && cd scroll-layers
pip install numpy scipy tifffile
python -m unittest recto.axisfree.test_axisfree recto.axisfree.test_trust recto.axisfree.test_rays recto.axisfree.test_weigh
```

Try it without a scan. The first command makes up a small roll of 16 windings, the second follows its sheets and takes about a minute:

```sh
python -m recto.axisfree.sample sample
python -m recto.axisfree sample_out sample/*.npz --microns 9.362 --sure
```

It should end with 2 surfaces, 76 chains of relative windings, and 5 lines along the sheets. Almost all of it is one sheet that goes round nearly 16 times.

On a scan there are two steps. [The network](#from-a-raw-scan) turns a box of the scan into tiles in a folder `field`. The solver turns the tiles into surfaces and constraints:

```sh
python -m recto.axisfree out field/*.npz --microns 9.362
```

Open `out/*.tifxyz` in VC3D on the scan. All positions are written in voxels of level zero, whatever level the tiles come from: a voxel of the tiles times `scale`, as VC3D and the spiral fit read them. `--trusted` sets how sure a step has to be to enter `relative_windings.json`, and `--sure` adds [the two surer files](#surer-marks). `sheets.json` lists area, turns, stretch and winding number, largest sheet first. Winding numbers rise outward, like `wind_a`, from an arbitrary start; `winding_share` says how much of a sheet agrees with its number. Each surface also carries `quality.tif`, 0 to 1, one value per vertex: how well the patch under it is tied to its neighbours and how clearly the network sees its written side.

The tiles are `.npz` files, overlapping or not. Any network will do that can fill them:

| Array | Meaning |
|---|---|
| `origin_zyx` | voxel of the first element, counted at the level of the tile |
| `scale` | optional, side of a tile voxel in voxels of level zero. 1 if missing |
| `crest` | uint8, probability of the recto surface × 255 |
| `s_recto` | uint8, signed distance to the recto surface, (value − 128) / 25 voxels |

`ct4`, the CT averaged over 4 × 4 × 4 voxels, is optional. With it, sheets that lie in air are left out of the surfaces and of the constraints.

### From a raw scan

Install [atlas-phase-unwrap](https://github.com/stephen-side/atlas-phase-unwrap) as its authors describe and point the command at a box of any OME-Zarr scan with voxels near 9.4 µm. It downloads the weights once. Without a GPU, take `torch` and `torchvision` from the CPU index of PyTorch (`--index-url https://download.pytorch.org/whl/cpu`), both from the same one.

```sh
git clone --depth 1 --filter=blob:none --sparse https://github.com/ScrollPrize/villa.git villa
git -C villa sparse-checkout set dinovol
export DINOVOL_PATH=$PWD/villa/dinovol
pip install torch torchvision safetensors huggingface-hub httpx numcodecs zarr einops timm
pip install --no-deps git+https://github.com/stephen-side/atlas-phase-unwrap.git@6082f4f13c2c7aee7c3f3815cb5cfb3a5e6c1b48

python -m recto.axisfree.atlas_field field \
  --volume https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0139/volumes/20250728140407-9.362um-1.2m-113keV-masked.zarr \
  --box 6400 4160 2560 6768 4448 3904
```

The box is Z0 Y0 X0 Z1 Y1 X1. This one, about 135 cubes, takes about 15 minutes on four CPU cores that compute in bfloat16 (AMX), over an hour on others and a few minutes on a GPU. A larger box is cut into tiles that share 32 voxels, and a stopped run goes on where it stopped. Use a new folder for every box. For a scan with finer voxels choose the level near 9.4 µm, such as `--level 2`, give the box in voxels of that level and its voxel size as `--microns`. The tiles remember their level in `scale`. Tiles of different levels in one call are refused.

## How it works

1. **Patches.** The crest above 0.4 is thinned to its medial surface and cut into patches about eight voxels wide. The sign of `s_recto` turns every normal toward the written side.
2. **Links.** Patches that touch attract each other, less when they are not coplanar. Patches at the rim of a hole also link across gaps of up to 32 voxels when they lie in one plane. A link loses weight when the distance to the sheets in front and behind changes suddenly, which is what happens when a trace jumps to its neighbour.
3. **Conflicts.** From every patch we walk along the normal through up to six facing sheets. Two patches met this way belong to one sheet only if that sheet has turned in between. We add up the rotation of the normal along the walk and forbid a join at that relative turn. This replaces the axis: a spiral can close on itself after 360°, and two neighbours in a flat stack never can.
4. **Joining.** Links and conflicts are contracted greedily, strongest first. Every pair of pieces keeps separate sums for each relative turn. Slabs of 192 slices are solved on their own up to the clear joins, then all pieces of all slabs are joined together.
5. **Flattening.** Every sheet is unrolled by least squares on its links, first the angle of the vertical, then the positions, with a few rounds of rigid correction. The grid follows the patches and stops 20 voxels after the last one, along the tangent plane. Folded cells and crossings are dropped.

Nothing is fitted to the scroll at hand. All constants are in the code. They were chosen on PHerc. 500P2, z 4992 to 5951, and checked on the crown region of PHerc. 139.

## Limits

- A sheet can come out in several pieces, and two sheets can come out as one. The table says how often. The surfaces do not mark these places, only the lines and chains of `--sure` avoid them; compare a long surface with its neighbours in `sheets.json` before trusting it.
- The trust is careful where sheets are close. Of the steps shorter than 9 voxels fewer than 7% reach 0.95, of those longer than 12 voxels 80 to 93%. The layers of one torn sheet lie 6 to 10 voxels apart, so short steps are the ones to doubt, but pressed parts of a scroll get few marks.
- Where two sheets are pressed so hard that the network sees one crest, one of them is missing and the other can jump. Follow `quality.tif` there and look at the scan.
- Surfaces go on for 20 voxels past the last patch, along its plane. About 3% of the area on PHerc. 139 has no evidence of its own. `python -m recto.axisfree.support out field/*.npz` marks it.
- `z` has to run roughly along the scroll, within about 40°. The tool needs no centre line, but it counts turns about z.
- The tool unrolls whatever the network marks as a sheet. Container walls and mask edges can come out as surfaces. `ct4` removes those in air, not those in solid material.
- The written side comes from the network. On a slab of PHerc. 500P2 it agreed with the winding order on 95% of the vertices.
- Tested on scans with 9.4 µm voxels only.
- A slab over a full cross-section of 13 million voxels per slice needs about 8 GB of memory.

## Credits

The surface network is [atlas-phase-unwrap](https://github.com/stephen-side/atlas-phase-unwrap/tree/6082f4f13c2c7aee7c3f3815cb5cfb3a5e6c1b48) by stephen-side, MIT, built on the DINOvol backbone of the Vesuvius Challenge team. We use its crest and signed distance as they are and replace its tracing and stitching. [HerculeX](https://github.com/adambetka2/HerculeX/tree/d1d5c6cf2c4ebc9788efed03323bdba34d4bea52) by adambetka2 traces sheets from the same evidence with its own method; we only compare with it. CT and reference meshes come from the Vesuvius Challenge open data.
