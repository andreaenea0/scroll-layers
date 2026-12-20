# Propose repairs inside an existing sheet

Use `holes` when one pitch-20 TIFXYZ has an enclosed missing region and the surrounding surface follows the correct sheet. The command finds the gaps itself. It preserves every originally valid XYZ value and writes a new surface only if at least one proposal survives. A missing region could represent a real tear. Check each addition against native XY slices before accepting it.

## Try it on an unaltered reference

```bash
python -m bench.hole_example --cache cache --fetch --out output/gaps
```

This example uses [PHerc1447, acquisition 20250521151220](../regions/second/registration-plan.json). It checks the original files, executes the CLI, reads back every existing vertex and verifies that the review points land on new vertices. The input has 14,600 known positions and 17 enclosed gaps. The standard screen proposed **59 new positions across five gaps**, adding 101 complete quadrilaterals. See `proposed.tifxyz`, `review.json` and `report.json` in the new folder.

Of the original vertices, 2,744 lie outside the array extent for this registration. The example uses `--preserve-outside`. That flag keeps such measured coordinates unchanged and skips any patch with an out-of-volume collar. It cannot certify the registration. Use it only after confirming the volume yourself.

## On your data

```bash
scroll-layers holes --surface known.tifxyz --volume scan.zarr \
  --screen standard --out proposed.tifxyz --review-points review.json
```

A local OME-Zarr needs the `zarr` extra. Supply the original native grayscale CT. For a public Vesuvius URL include `--cache cache` and, on first use, `--fetch`. Keep output files outside your input folder. The CLI writes a new geometry and mask, with provenance and the reason for each abstention in `meta.json`. It does not copy links, annotations or extra channels. Exit 3 means no complete repair was proposed. Review markers use the VC3D v1 interchange, one per accepted gap.

1. Find enclosed components with eight-neighbor connectivity. Skip open boundaries, components over `--max-vertices` (at most 500) and incomplete two-vertex collars.
2. Solve for a low-bending patch with fixed measured positions. Register the local normal profiles to raw CT. Blend the two- and four-step corrections using distance from the rim and consistency of motion.
3. Recheck the float32 geometry, native CT profiles and every affected face on a 5 × 5 probe grid. Reject insufficient support, unstable normals, excessive stretch, shear or displacement, and inconsistent rim geometry.
4. Check for collisions with nonlocal faces on the supplied mesh. Ambiguous close encounters can reject a repair. An adjacent winding absent from the mesh is invisible to this check.

The `strict`, `standard` and `wide` settings change geometric tolerances only. All three keep the same CT observation rule. No mode reconstructs an intensity or infers whether a tear physically exists.

## What we measured

[Six public meshes](../evidence/revised/natural-gaps.json) contained 51 bounded components. Only the five PHerc1447 components above passed. Of the 46 others, 31 lacked sufficient CT support, eight lacked context, two had an out-of-bounds collar, one was too large and four failed geometry checks. There are no reference coordinates inside these real gaps. The following controlled experiment asks a different question.

We took the [50 observed gap shapes](../regions/footprints.json) within the size cap, translated each once onto each of [seven separate intact areas](../regions/third/registration.json) and hid all covered vertices. The positions came from a fixed hash. Fitting used the two-vertex collar and CT. The reference stayed separate for measurement. This gives 350 cases and 25,417 hidden vertices, with repeated shapes and potentially overlapping placements. Each distance is to the original vertex at that index. The test rewards recovery of the original chart as well as closeness to the sheet.

| Proposal | Cases emitted | Within 4 voxels / emitted | At least 8 voxels away | Entire cases within 4 |
|---|---:|---:|---:|---:|
| Bending only | 350 | 21,982 / 25,417 | 723 | 217 |
| CT, two iterations | 350 | 23,911 / 25,417 | 233 | 229 |
| Adaptive, before safeguards | 350 | 24,017 / 25,417 | 201 | 223 |
| Strict | 30 | 324 / 324 | 0 | 30 |
| **Standard** | **55** | **1,077 / 1,090** | **0** | **52** |
| Wide | 65 | 1,526 / 1,563 | 0 | 57 |

The adaptive candidate improved within-four-voxel coverage from 85.07% to 93.85% with equal weight per acquisition. The median of per-gap median absolute normal offsets rose from 0.737 to 0.867 voxels. The two-iteration variant recovered six more entire gaps than adaptive. The safer standard output covered only 1,090 of 25,417 hidden locations. The absence of distant errors on that subset cannot be extrapolated to all gaps.

[Protocol](../evidence/third-plan.json) · [Per-case measurements and rejection reasons](../evidence/revised/gaps-third.json) · [Source credits and terms](../DATA_SOURCES.md)

## Reproduce the controlled test

Run from the checkout. Use separate directories for a new run.

```bash
python -m regions.holes prepare --meshes cache/mesh --out output/hidden --fetch
python -m regions.holes predict --cache cache --out output/hidden --fetch
python -m regions.holes score --meshes cache/mesh --out output/hidden
```

Each case in this benchmark tests a single gap. Multiple simultaneous proposals can also reject one another when running on a real, damaged chart.
