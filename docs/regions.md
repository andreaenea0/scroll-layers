# Where the guided fits fail

A large gain on an intact crop can disappear on a new acquisition. This page separates the geometry test, the decision to withhold unsupported faces and a simulation of subsequent edits. See [landmarks](lattice.md), [curves](spans.md), [repairs](holes.md) and [interactive corrections](edits.md) for the corresponding workflows.

## Measurement

Each trial starts from sparse, correctly corresponding XYZ positions on a native reference mesh. The algorithm can use the positions and the matching CT. The rest of the mesh is reserved for measurement. This gives unusually good initial conditions. Reference mesh errors, resampling, registration differences, real tears and wrong landmarks can all change the result.

For each reference face center, find the closest bilinear patch on the proposed surface. A hit requires distance at most **four native voxels** and normal cosine at least **0.8**. An abstention scores zero. Reverse agreement exchanges proposal and reference. We also count proposed face centers at least eight native voxels from the target. A low distant count alone can reflect a nearly empty output. A near match cannot establish winding identity. See [distance calculation](../bench/span_score.py) and [area and connected components](../regions/quality.py).

### Seven regions on three further acquisitions

The [third study plan](../evidence/third-plan.json) produced 9.740 cm² in seven intact regions with 1,176 supplied positions. Four come from PHerc0172, one from PHerc0343P and two from PHerc0500P2. Give each acquisition equal weight by averaging its regional fractions first. The last two columns instead count individual faces.

| Fit | Coverage | Reverse | Reference hits / 34,704 | Distant / proposed |
|---|---:|---:|---:|---:|
| Cubic spline | 53.77% | 54.25% | 17,223 | 9,869 / 34,704 |
| Auto | 51.92% | 85.13% | 11,734 | 358 / 13,554 |
| Registered | 54.00% | 86.93% | 12,386 | 307 / 14,049 |

The registered fit lost to the spline in pooled hits. PHerc0172 accounts for four of the seven regions and its missing or dark CT often triggered rejection. Registering adjacent profiles helped over auto in the aggregate, but the reviewed output still had 307 distant faces. The first 439 of 2,184 ranked inspection blocks contained 206 of those faces, compared with about 62 expected under uniform sampling. [All trials and review ranks](../evidence/revised/registered-third.json)

**Can an initial edge replace these landmarks?** In a separate [five-step experiment](../evidence/revised/growth-third.json), each step received the previous estimate. Only one of seven starts reached row 40 without a connected group of nine or more distant faces. The stricter policy reached it zero times. Equal-acquisition coverage was 18.40% compared with 15.07% for straight continuation. Pooled central hits were 664 versus 684 out of 5,040. Across the complete proposals, 10 of 1,443 faces were distant versus 8,042 of 10,080 on straight continuation. This is a drift test. Use verified intermediate landmarks for long spans.

### Reconstruction and placement matter

[Six paired cases](../evidence/revised/vctomo.json) have a second reconstruction of the same acquisition. We used the separately registered reference for each version, including its own guide positions. The pairs are correlated. Changes include both CT and registration.

| Acquisition | Regions | Original coverage | VCTomo coverage | Distant / proposals, original | Distant / proposals, VCTomo |
|---|---:|---:|---:|---:|---:|
| PHerc0172 | 4 | 9.67% | 35.88% | 32 / 2,336 | 225 / 9,225 |
| PHerc0306B | 2 | 91.04% | 72.35% | 101 / 10,128 | 56 / 7,991 |

Never reuse landmarks in an acquisition merely because the scroll name matches. Check the [coordinate frame](points.md) and individual slice positions.

In a [placement stress test](../evidence/revised/guide-errors.json) on the eight second-study regions, equal-scroll registered coverage was 79.01% using exact coordinates. A deterministic displacement of ±2 native voxels along the estimated normal at every landmark reduced this to 77.50%. Adding a 20-voxel tangential slip on alternating rows gave 76.88%. These perturbations do not reproduce the difficulty of identifying a winding from scratch.

### Twelve regions at two physical resolutions

The [fourth plan](../evidence/fourth-plan.json) compared observation policies on a fixed fit. Each scan has four 72 × 72 regions, each with a measured reference. All three groups have the same number of faces. Four voxels correspond to 31.64 µm on PHerc0172 but only about 9.6 µm on the two finer scans. The full reference covers 6.008 cm². The PHercParis4 regions share one source segment.

| [49-landmark fit](../evidence/revised/lattice-fourth.json) | Coverage | Reverse | Distant / proposed | Matched cm² | Connected cm²* |
|---|---:|---:|---:|---:|---:|
| Cubic spline | 50.23% | 50.59% | 16,479 / 62,208 | 2.259 | 1.841 |
| Original lattice | 23.86% | 35.23% | 16,118 / 41,203 | 0.632 | 0.237 |
| Strict screen | 27.23% | 37.30% | 16,486 / 44,449 | 1.108 | 0.319 |
| Compact screen | 42.84% | 45.32% | 17,160 / 57,787 | 3.453 | 2.820 |

\*Sum of each region's largest edge-connected group of matched **reference** faces. For the compact screen the analogous sum on the proposed mesh was 2.854 cm². Two disconnected proposals can contribute to one connected reference region.

Compact increased coverage over the original lattice by 18.98 percentage points and added 1,042 distant faces. It assumes that tiny enclosed clusters of zeros in the CT can represent clipped intensities. It cannot determine whether that assumption holds. The spline did better in total hits. The area metric favors PHerc0172, where the coarser native pitch gives larger faces and a larger absolute tolerance.

| Scan | 49 spline | 49 compact | 175 spline | 175 compact |
|---|---:|---:|---:|---:|
| PHerc0172 | 33.87% | 61.87% | 40.85% | 63.20% |
| PHerc1667 | 38.99% | 33.37% | 43.96% | 40.80% |
| PHercParis4 | 77.85% | 33.29% | 84.11% | 40.83% |

The [175-point registered control](../evidence/revised/register-fourth.json) with compact support covered 48.28% overall versus 56.31% for its spline. Treat either original solver with caution on the 2.4 µm data.

### Simulated corrections

We [fixed the review policies](../evidence/edit-plan.json) before scoring the twelve regions. Starting from the compact 49-landmark fit, each policy requested 4, 8 or 16 checks per region. Only after saving all requests did a simulated reviewer project each marker to the closest reference point among the surrounding six by six faces. Motions up to two voxels or above 32 were left alone. All accepted revisions rechecked support and attachment. The following table uses 16 requests per region, 192 in all.

| Policy | Moves retained / made | Gained / lost hits | Coverage | Matched cm² | Distant |
|---|---:|---:|---:|---:|---:|
| No revision | — | — | 42.84% | 3.45263 | 17,160 |
| Mixed | 142 / 144 | 2,093 / 865 | 44.82% | 3.49453 | 15,761 |
| Farthest | 148 / 149 | 2,386 / 873 | 45.27% | 3.49443 | 15,394 |
| Risk | 147 / 147 | 2,030 / 925 | 44.62% | 3.49748 | 15,807 |
| Random, mean of three | 143 / 145 | 1,772.7 / 743.3 | 44.50% | 3.49513 | 16,044.3 |

The mixed policy improved on no revision but had no clear advantage in area over the alternatives. Farthest (`--policy uniform`) had the most hits and fewest distant faces at this budget. Mixed and farthest covered 43.51% and 43.41% with four requests, then 43.93% and 44.13% with eight. At 16 requests the largest distant component under farthest still spanned 721 faces. Use new landmarks for a poorly initialized draft. Local corrections can also spoil previously correct matches.

[All 216 simulations](../evidence/revised/edits-fourth.json) include per-region retained movements, newly lost hits, largest components and CPU time. No human annotation speed or accuracy was measured.

## Replay

From the repository root with a working native build, use fresh result directories. Public downloads can be large. Keep the CT cache and allow the reference checks to finish. The plans above are internal records of decisions, without external preregistration.

```bash
python -m pip install -e '.[benchmark,zarr,vc3d]'
python -m bench.span_predict --guides regions/second/curves.json --fit register \
  --cache cache --fetch --out output/second/register
for mode in auto register
do
  python -m bench.span_predict --guides regions/third/curves.json --fit "$mode" \
    --cache cache --fetch --out "output/third/$mode"
done
python -m regions.third --meshes cache/mesh --fetch --run output/third --json output/third/results.json
for phase in jitter slip score
do
  python -m regions.placement --phase "$phase" --fit register --cache cache --fetch \
    --out output/error --original output/second/register
done
for phase in prepare predict score
do
  python -m regions.vctomo "$phase" --cache cache --fetch --out output/vctomo \
    --second-predictions output/second/register --third-predictions output/third/register
done
for phase in detach predict score
do
  python -m regions.rollout "$phase" --out output/growth --cache cache --fetch --meshes cache/mesh
done
python -m regions.fourth prepare --cache cache --fetch --out output/fourth
for layout in register lattice
do
  python -m regions.fourth "$layout" --out output/fourth --cache cache --fetch
  for phase in predict score
  do
    python -m regions.screens "$phase" --layout "$layout" --out output/fourth --cache cache --fetch
  done
done
for phase in request answer predict score
do
  python -m regions.edits "$phase" --out output/fourth --cache cache --fetch
done
```
