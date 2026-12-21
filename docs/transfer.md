# Repair a gap using a second trace

When two people or two runs traced the same sheet, one trace may cross a gap left by the other. The `transfer` command uses this overlap to adjust an existing TIFXYZ fill or propose a patch directly. It keeps all measured source vertices exactly fixed. It needs the **original with the holes** and another trace in precisely the same scan, level and XYZ frame. Its solver runs on a CPU without CT, model weights or registration software. It cannot establish that two traces belong to the same winding.

See the [native VC3D comparison](paired.md) for a separate experiment on PHerc0500P2 and PHerc0814. It includes a geometry-only control, all abstentions and the largest regression.

## Use it

```bash
scroll-layers transfer --original before.tifxyz --fill inpaint.tifxyz \
  --donor second-trace.tifxyz --out output/transfer --voxel-um 9.604
```

The example spacing is for PHerc.9B at level two. Omit it if you do not need a physical area. All inputs need the same isotropic mesh pitch between 16 and 22 voxels. Repeat `--donor` to offer up to 16 different traces. On each gap the solver selects by rim agreement and overlap. It rejects conflicting proposals. Check your volume registration first. The same pitch does not imply the same coordinate system.

Open `output/transfer/report.json` for one decision per attempted gap. The `donor` field is a zero-based index into the donor arguments. When at least one adjustment survives, the command also writes a new `surface.tifxyz` and VC3D `inspect.json` with the largest movement in each adjusted gap. The input files stay untouched. Exit 3 leaves only a report.

- **Refined** means a proposal to inspect. Review the center, the largest move and the rim on nearby XY planes. Compare fibers on the two traces. A different winding can agree locally, especially in compressed material.
- With `--fill`, on a rejection the output keeps the existing complete fill for that enclosed component. It does not certify the old fill. Components connected to the exterior and partial fills are omitted. Inspect `omitted_fill_positions`. Known positions moved by the upstream filling tool revert to the original coordinates.
- This procedure exports XYZ and a validity mask. It does not propagate unrelated point sets, annotations, texture channels or confidence maps.

If you have only one trace, use the separate [native CT hole proposer](holes.md).

## Without a provisional fill

```bash
scroll-layers transfer --original before.tifxyz --donor second-trace.tifxyz \
  --out output/direct --voxel-um 9.604
```

Omit `--fill` to leave every rejected gap completely empty. A temporary patch minimizes the squared five-point Laplacian with the surrounding coordinates fixed. It supplies normals for the same donor search. In direct mode the winning donor must intersect every missing position and at least 95% of the one-ring. At least 90% of these observed surrounding intersections must lie within two voxels of the input and the median discrepancy must be at most 0.8 voxels. `max_shift` is measured from the temporary patch. The solver skips negligible corrections and can miss flat, well-supported continuations.

On the [38 artificial gaps](../evidence/revised/donor-gaps.json) below we also tried this mode, **after** seeing the results with an existing fill. We used the development set to choose the support thresholds. The means and counts in this table cover only accepted positions, and compare the predictions with Inpaint at exactly the same positions. No input fill entered the solver.

| Group | Proposed gaps | Vertices | Mean absolute normal error, Inpaint → direct mode | Above four voxels | New above four |
|---|---:|---:|---:|---:|---:|
| Development | 15 / 24 | 3,123 / 5,160 | 1.122 → 0.323 | 85 → 0 | 0 |
| Replication | 4 / 14 | 452 / 1,786 | 1.145 → 0.502 | 26 → 6 | 6 |

The mean fell on all 19 accepted gaps. The six errors over four voxels in replication all occurred at new positions. For a test with an existing fill and a much wider set of cases, see the next section.

### Original missing areas

The [unchanged source traces](../evidence/revised/donor-original.json) from vc-inpaint-trust have 80 enclosed gaps on PHerc.9B, 88 on PHerc1447 and none on PHerc0139 or PHerc0800. Offering every other available trace within each group produced **one proposed patch** of 72 vertices on PHerc.9B. The source is `20250919064353`, with donor `20250919125754`. All 72 normal intersections were present. The median rim discrepancy was 0.346 voxels and the largest move was 3.90 voxels from the temporary patch. These measurements describe consistency. There is no reference surface inside this hole.

```bash
python -m bench.donor_gaps predict --cache cache/inpaint --fetch --out output/empty
python -m bench.donor_gaps score --cache cache/inpaint --out output/empty
python -m bench.donor_gaps natural --cache cache/inpaint --out output/empty
```

The last command checks the CLI and the reloaded XYZ, mask and review points on 21 original surfaces. It writes the proposal in `output/empty/natural/PHerc0009B/review-20250919064353`. Open the surface and `inspect.json` in the level-two XYZ frame of scan `20250820154339`. The peak marker occupies row 72, column 274, counted from zero.

![PHerc.9B before filling, a minimum bending continuation and the donor proposal, with matching XY sections](../evidence/PHerc0009B-empty.png)

The three XY cuts pass through the upper boundary, the center and the vertex with the largest correction. A dark discontinuity remains in the middle of the flattened region. Even with CT available throughout the patch, this could be a physical break. Do not treat the proposal as verified material. Regenerate the figure with the exact same geometry and CT using the following command.

```bash
python -m bench.donor_panel --study output/empty --cache cache/inpaint --fetch \
  --out images/PHerc0009B-empty.png
```

## Paired check on PHerc.9B

We used [Alex Thimonier’s public validation package](https://github.com/alexthimonier/villa/tree/9f296e2cf88501fadb0c1aec0a4feef74c8cb523/validation/inpaint-9b) for [Villa PR 3008](https://github.com/ScrollPrize/villa/pull/3008) and the original meshes from [vc-inpaint-trust v0.1.0](https://github.com/daskaersan/vc-inpaint-trust/releases/tag/v0.1.0). Each example uses the released Inpaint fill and the single paired donor ID from the published design. Before indexing any donor, we removed all 38 withheld discs from their respective source meshes. No hidden target coordinates, reference normals, alternative methods’ depths or CT enter the refinement.

The first 24 windows were used for development. We [fixed the numerical sources and comparisons](../evidence/overlap-plan.json) before applying this method to the 14 replication windows. The authors’ baseline scores were already public. The cases share a scan and several source traces. Thirteen replication holes have radius six and ten use the same pair of traces, so this is a narrow test of transfer where a donor is available.

**Each error is the absolute displacement from the withheld automatic trace along its original normal, in level-two voxels of 9.604 µm.** The means and percentiles pool all removed positions, including any deferrals. “New” counts positions which exceeded a threshold only after the adjustment. “Rotation” is the maximum change in orientation relative to the Inpaint fill across touched triangles using both diagonals. Public comparison columns are recomputed from the released coordinates. Smaller values are better.

### Replication · 14 gaps and 1,786 removed positions

| Method | Mean | Median | 95th percentile | Over 4 | New over 4 | Over 8 | Rotation |
|---|---:|---:|---:|---:|---:|---:|---:|
| Standard Inpaint | 1.249 | 0.865 | 4.046 | 94 | 0 | 0 | 0° |
| Rim consensus | 1.228 | 0.867 | 3.879 | 86 | 1 | 0 | 11.1° |
| Full projection | 0.915 | 0.390 | 3.722 | 81 | 10 | 0 | 24.5° |
| Damped transfer | 0.940 | 0.473 | 3.512 | 76 | 5 | 0 | 18.9° |
| **Scroll Layers** | **0.506** | **0.282** | **1.732** | **15** | **2** | **0** | **26.1°** |

All 14 gaps improved in mean error against the standard fill and 12 improved against damped transfer. Of 94 positions above four voxels, 81 returned to or below the threshold. Both new crossings occurred in 9R-04. Damped transfer had a lower mean in 9R-07 and 9R-14. Scroll Layers permits larger rotations and movements. Its largest move was 8.93 voxels here. Check those locations before trusting the result.

### Development · 24 gaps and 5,160 removed positions

| Method | Mean | Median | 95th percentile | Over 4 | New over 4 | Over 8 | Rotation |
|---|---:|---:|---:|---:|---:|---:|---:|
| Standard Inpaint | 1.794 | 1.064 | 6.027 | 594 | 0 | 120 | 0° |
| Rim consensus | 1.789 | 1.062 | 6.022 | 587 | 2 | 120 | 3.8° |
| Full projection | 1.248 | 0.379 | 5.861 | 489 | 3 | 120 | 21.4° |
| Damped transfer | 1.314 | 0.496 | 5.861 | 486 | 0 | 120 | 15.9° |
| Scroll Layers | 0.610 | 0.273 | 2.751 | 121 | 6 | 1 | 29.3° |

Scroll Layers improved mean error against Inpaint on all 24 development gaps. It introduced no new crossings of eight voxels. The largest displacement was 18.83 voxels. These are exploratory results, especially the reduction from 120 to one severe error. The replication baseline had no errors over eight voxels, so that reduction could not be replicated there. The six donor indexes took 0.17 CPU seconds to construct, followed by 0.43 CPU seconds for all 38 refinements on the test machine. This excludes downloads, reading the packages and rendering.

### Native CT check

The first rows are the first window in each group. The third is the smallest improvement in the replication group and the fourth shows its two new crossings. Each 500 µm bar uses nominal grid scale. XY positions come from the reference centers. All candidate views sample identical CT, without synthetic texture. Local agreement on a slice cannot prove that the correct sheet was followed everywhere.

![Surface views and matched XY intersections on PHerc.9B for the reference, original fill, published damped correction and Scroll Layers.](../evidence/PHerc0009B-transfer.png)

[Full measurements and input hashes](../evidence/revised/overlap.json) · [Data credits](../DATA_SOURCES.md)

## How often does a donor help without a supplied pairing?

We also offered **every other trace of the same acquisition** from the public vc-inpaint-trust held-out package. We used the intersection of valid donor vertices across all the punched versions of each trace. Each source trace was excluded from its own pool. This removes the need to specify a candidate ID per gap. The study shares PHerc.9B traces with the window comparison. Its 242 artificial holes come from 27 runs, including repeated uses of the same traces. The separate 20-hole PHerc1447 case excluded by the original authors for alignment is reported separately.

| Acquisition | Gaps | Changed | Mean before | Mean after | Over 4 before → after | Over 8 before → after |
|---|---:|---:|---:|---:|---:|---:|
| PHerc.9B | 160 | 27 | 2.389 | 2.281 | 3,591 → 3,449 | 1,207 → 1,191 |
| PHerc0139 | 43 | 0 | 1.576 | 1.576 | 1,741 → 1,741 | 240 → 240 |
| PHerc0800 | 18 | 0 | 1.739 | 1.739 | 223 → 223 | 77 → 77 |
| PHerc1447 | 21 | 0 | 0.979 | 0.979 | 7 → 7 | 0 → 0 |
| **Cohort** | **242** | **27** | **1.969** | **1.914** | **5,562 → 5,420** | **1,524 → 1,508** |
| Separate PHerc1447 | 20 | 0 | 3.235 | 3.235 | 887 → 887 | 366 → 366 |

Of 48,918 removed positions, 3,379 were in changed gaps. In that selected subset the mean went from 1.361 to 0.566. Every changed gap improved on average. Seven positions newly exceeded four voxels and none newly exceeded eight. The largest error in the whole cohort remained 94.19 voxels. **The main limitation is finding another trace on the same sheet.** This test produced no updates on the three other scrolls. The upstream trust method labels confidence in the original fills. We evaluated the geometric change to the fills, without using those labels to select points or claiming a comparison of risk classifiers.

[All 262 gaps, including the separate cohort](../evidence/revised/overlap-pool.json)

## Method

1. Index complete donor quads by their centers. Initialize a donor chart position by proximity. At each source point solve for a normal intersection by adjusting both donor chart coordinates. Use cubic interpolation where a full 4 × 4 neighborhood exists and bilinear interpolation otherwise.
2. Reject a weakly covered or ambiguous overlap. Check normal directions and continuity of donor coordinates. Require at least 75% of the rim and 60% of the hole to have intersections and no unsupported interior vertex more than four grid steps from an intersection.
3. Extend the donor depth through small breaks by minimizing bending, gradient and displacement penalties. Separately estimate the signed mismatch from the known collar with a screened biharmonic solve. Subtract this field to keep the seam fixed. Attenuate corrections that follow a strong rim bias in the same direction. Reduce the amplitude if fewer than 80% of intersected rim points fall within two voxels.
4. Limit the rotation of affected triangles to 30° and changes in edge length to 20%. Check for unresolved contacts with nonadjacent parts of the supplied mesh. Restore rejected fills and repeat contact checks as needed. This cannot exclude contact with a surface absent from the source.

The method handles complete enclosed fills with at most 500 vertices, spans of at most 36 grid positions per axis and three intact rows around their bounding boxes. Tolerances are in the units of the input frame. They were set using PHerc.9B. Reassess them before use at a different scale.

## Reproduce

From the [installed checkout](../README.md#try-it-on-real-ct), allow about 80 MB for the two numerical packages. The first command verifies both published digests. The figure command additionally fetches cropped CT blocks. Run each step with fresh destinations as shown.

```bash
python -m bench.overlap_trial predict --cache cache/inpaint --fetch --out output/paired
python -m bench.overlap_trial score --cache cache/inpaint --out output/paired
python -m bench.overlap_trial example --case 9R-01-r6 --cache cache/inpaint \
  --out output/one --compare output/paired
python -m bench.overlap_pool predict --cache cache/inpaint --out output/pool
python -m bench.overlap_pool score --cache cache/inpaint --out output/pool
python -m bench.overlap_panels --study output/paired --cache cache/inpaint \
  --fetch --out output/overlap.png
```

The example writes original, filled and donor TIFXYZ directories plus the revised geometry and report. It checks every output coordinate against the corresponding numerical prediction. We verified this route on the first window in each group.
