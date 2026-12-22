# A normal-ray comparison with Core Peel on the same three panels

[Andreas Hadjinicolaou's Core Peel](https://github.com/AndreasHad04/herculaneum-core-peel/tree/a343a510b47ebb95caf5cc0138b147ad630c0159) can move a grid along local Q tangents, including through a bend that a height graph cannot express. Its X5c experiment is a different task on PHerc. 358. We do not have the exact bounding box and the eight seed coordinates of that run. We will compare the methods at **the same native locations** with no supplied normal.

This decision precedes running Core Peel on these panels and seeing the normal-ray scores. The [first one-mark test](ink-phase-results.md) has already been scored by a different correspondence rule. The geometry, panel statistics and earlier results are known. This follow-up compares to an external algorithm. None of the three panels is new.

## Inputs and four controls

* The exact 36 native CT cubes, three starting points, 522,481 evaluated sites and 135,310 positives of [the one-mark test](ink-phase.md#locked-transfer-and-comparison). There is **one** mark per panel and zero displacement. A method sees the same CT layout and one native point. Reference positions and ink classes are used only for the schedule, simulated click and evaluation.
* Use the [frozen one-mark correction](https://github.com/andreaenea0/scroll-layers/tree/c25544057517f09d2b25bed71b52ab5c61174db5) with M7 for 500P2 and 841 and CT tilt for 9B. Include one-mark Ink Slope. Neither receives a reader score.
* Use the unmodified `grow` function from [qsurf.py](https://github.com/AndreasHad04/herculaneum-core-peel/blob/a343a510b47ebb95caf5cc0138b147ad630c0159/qsurf.py). Use radius ⌈box diagonal / 8⌉ grid steps. This allows roughly half a native diagonal in each direction at its pitch of four voxels. Keep all filled sites. Run Q propagation with **snap 0** (as in the default evaluation) and **snap 1** (as in growth). Include a third run with no snap and the same underlying pitch-four CT gradient products that supply our starting grid. For the latter only, blur at 8 native voxels and use a 0.05 gap after trace normalization. It is an input control, separate from WSM.
* Supply Q and band predictions from [ScrollPrize WSM v3](https://huggingface.co/scrollprize/winding_surface_model_v3/tree/c465422ef757649cbe3e4c9e0c98316129453e71), EMA step 29,000. Use the [HoloLock PyTorch model](https://github.com/HassamGani/hololock/blob/d869f6392206efa13490831710f83812fcf1c75e/scripts/wsm_v3_model.py) with a checked weight digest. Fit 128³ native tiles on CPU, evenly spaced on the even lattice with target stride 96 or less between starts. Use zeros in the uncovered part of the rectangular CT box and constrain growth to the original tile union with the same ten-voxel rim. Average nonoverlapping 2³ blocks, store as half precision and blend in float32 with a separable triangular window floored at 1/16 per axis. Use the resulting float Q and band at half resolution. This is a new way to supply the fields. It is not a reproduction of Villa's full-volume generation settings or the published X5c numbers.

## Decision rule

Rebuild native float32 XYZ for each chart at export precision. Use complete quads with four sides no longer than two grid pitches and diagonals no longer than twice the nominal diagonal, nondegenerate triangles and agreeing orientations. Split each quad from upper left to lower right. All methods use the **same rays**, including the ones that failed the earlier test.

1. At every eligible public reference vertex, intersect the line along its unit normal with the predicted triangles. Accept a hit up to **four native voxels** from the vertex, either orientation, with absolute cosine at least √0.5. Reject grazing or competing hits inside ±6. Count all omitted and ambiguous vertices as misses. Do not select orientation using the labels. This test cannot determine the physical recto face.
2. Count the largest connected reference area in mm². A quad needs four accepted corners on the same predicted chart component, with projected edges in XYZ and nominal chart space ≤4 × max(1, reference edge length). Connected regions share edges. This prevents a grid switching to a detached patch from scoring a continuous bridge.
3. Give each panel equal weight. Require larger mean accepted percentage, higher mean positive coverage and larger mean continuous area than **both** WSM arms. Show individual losses, ambiguity, a wider ±12 guard, sites at least 64 voxels from the mark and a secondary nearest-distance result with both charts sampled at one-voxel nominal pitch. No extra marks or retries with different starting points.

The test measures coverage of a known patch. Material outside it has no precision label. Do not extrapolate to new rolls or equate area with a reading. Credit to [Angelotti et al.](https://scrollprize.org/data#how-to-cite), the Vesuvius Challenge, [HTC682 and the contributing annotation teams](https://github.com/HTC682/ink-in-3d/blob/e6c80d47f83d19d056ad8aad7da31a146c3afa03/SOURCES.md). Data and derived measurements under [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). No source images, weights or derived geometry are redistributed.

## Reproduce the comparison

Use the [CPU setup](hunt-demo.md#install) and add `opencv-python-headless`. Start in the repository root on Linux. Compile [the ray tests](focus-rays.md#reproduce). The panel runner needs no ink reader. Use a fresh cache. The WSM weights take about 1.18 GB. The 853 cached half-grid predictions for Q and band require about 2.7 GB, plus CT, M7 and working space. The full run can take hours on CPU.

Fetch the two external MIT implementations at the exact commits below. They are credited above and each retains its own license. The pinned HoloLock loader needs just the indicated change to load a memory-mapped checkpoint with `weights_only=True`. The external model is [ScrollPrize's release](https://huggingface.co/scrollprize/winding_surface_model_v3/tree/c465422ef757649cbe3e4c9e0c98316129453e71). Check its terms before use. No copy of the model is included here.

```sh
set -e
git clone https://github.com/AndreasHad04/herculaneum-core-peel.git core-peel-src
git -C core-peel-src checkout --detach a343a510b47ebb95caf5cc0138b147ad630c0159
git clone https://github.com/HassamGani/hololock.git hololock-src
git -C hololock-src checkout --detach d869f6392206efa13490831710f83812fcf1c75e
mkdir peel-model
echo 'ee0eed78f75be575ae5ddc03cdcc4d1133a2af9fe181d49d5d013a3509da5e20  core-peel-src/qsurf.py' | sha256sum -c -
echo 'd3b9a2303008089a447433b424e79a6514549b6ed281ddb456da42d1d46a53eb  hololock-src/scripts/wsm_v3_model.py' | sha256sum -c -
sed 's/weights_only=False/weights_only=True, mmap=True/' hololock-src/scripts/wsm_v3_model.py > peel-model/wsm_v3_model.py
echo '1cd9f14423c7694c10616a859266c8b8ef0f6d6b11463f137dc38acfeb095ebb  peel-model/wsm_v3_model.py' | sha256sum -c -
curl -fL 'https://huggingface.co/scrollprize/winding_surface_model_v3/resolve/c465422ef757649cbe3e4c9e0c98316129453e71/winding_surface_model_v3.pt' -o peel-model/wsm.pt
echo 'f4a8747c12cf499ead3cb25ece58ee812b20f88eb102768046b8b601c720e0d9  peel-model/wsm.pt' | sha256sum -c -
export PYTHONPATH="$PWD/core-peel-src:$PWD/peel-model"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2
cc -std=c99 -O3 -ffp-contract=off -fPIC -shared recto/winding/rays.c -o recto/winding/rays.so -lm
python3 -m recto.winding.test_bridge --scale
for panel in PHerc0009B PHerc0841 PHerc0500P2
do
  python3 -m recto.winding.peel_testbed "$panel" --cache cache --fetch --out peel-run --weights peel-model/wsm.pt
done
```

[Runner](peel_testbed.py) · [Growth adapter](panel_grow.py) · [Ray projection](bridge.py) · [C99 triangle intersections](rays.c)

* `--task controls` runs the three controls. `--task predict` makes Q and band. `--task score` reuses the saved tiles. `--limit 20` makes up to 20 more predictions, allowing short batches. Use only a trusted cache built with the same version. The runner compares CT digests before reusing predictions during the prediction stage. The scoring stage trusts its input directory.
* Supply the exact one-click position to `grow`. Core Peel's full CLI can recenter the seed on band signal even with propagation snap disabled and can reject a grid by minimum fill. We did neither. Band zero is not a mask. With pitch two in the Q field, half-grid voxel i is centered on native coordinate 2i + 0.5 relative to the box origin.
* Our benchmark pools all raw network outputs, including at the CT mask boundary. It does **not** condition pooling on foreground, round Q to int8 or round band to uint8. Unlike a full-volume model, each patch sees a 128³ window, including padding by zero CT when the tile union is not rectangular. The first 20 9B tiles computed just the two needed heads with the same backbone, decoder and operators. The remainder also computed phase, which is not used in this comparison. Floating-point variation and especially the Q eigenvalue gap threshold can affect growth. The `source` digests in the output cover the ordered CT tile hashes and the blended float32 arrays.
