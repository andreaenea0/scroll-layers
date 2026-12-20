# Does the proposed surface follow material in another acquisition?

[Proposal and instructions](README.md) · [Overlap survey](catalog.md) · [All counts](fine.json) · [Raw CT code](fine.py) · [Two-scan comparison](transverse.py)

**On 41,732 comparable rays between w045 and w047 the proposal matched 21,386 separated peaks in the second CT. Translating the experiment by 128 voxels gave 15,108 matches.** There is considerable chance agreement. The results support an intervening band in parts of the footprint. Its connection through the turn and the side carrying writing remain open questions.

The geometry was already fixed for the [original experiment](results.md). These additional checks are exploratory. We use intensities of the separate 1.129 µm acquisition at pyramid level 2 (4.516 µm). This is a different measurement from the earlier centerline-label check. The comparison uses a public affine transform. Local registration errors and mosaic seams can move tissue by several native voxels.

## Five intervals

Each entry counts intersections within four native voxels of an interior peak. The denominator includes valid CT profiles without an intersection. The low threshold is 65 here. Other thresholds are given in the [numerical file](fine.json).

| Middle index | Valid | Any eligible peak | Public mesh | Midpoint | Local M7 | VC3D out | VC3D in | Review |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 40 | 36,841 | 24,016 | 18,135 | 12,469 | 18,852 | 12,558 | 15,743 | 19,134 |
| 44 | 41,139 | 24,123 | 18,986 | 13,848 | 19,553 | 13,236 | 15,899 | 19,791 |
| 46 | 42,245 | 26,640 | 5,083 | 14,246 | 21,463 | 13,658 | 17,497 | 21,694 |
| 48 | 44,885 | 23,181 | 17,556 | 12,057 | 18,543 | 12,156 | 14,726 | 18,833 |
| 52 | 53,900 | 24,741 | 20,919 | 17,420 | 20,675 | 14,766 | 18,103 | 21,169 |

Winding 46 is the [overlap case](catalog.md). The other rows are known controls either side of it. W044 and w048 were used during solver development. W040 and w052 were in the original removal test. The additional raw-scan analysis and these four controls were chosen later. Even the known public surfaces miss many peaks. This criterion rewards proximity to separated material, which differs from accuracy on a particular sheet or side.

## Translation control on 45–47

Move only the second scan query by +128 native X voxels before mapping into the fine volume. Use profiles valid in both placements. The displacement is about 1.20 mm. It can still intersect real layers.

| Low threshold | Review | Shifted review | Local M7 | Shifted local | Public w046 | Shifted w046 |
|---|---:|---:|---:|---:|---:|---:|
| 50 | 17,367 | 12,559 | 17,183 | 12,446 | 3,655 | 3,146 |
| 65 | 21,386 | 15,108 | 21,165 | 14,970 | 4,865 | 3,926 |
| 80 | 25,146 | 17,465 | 24,891 | 17,307 | 6,110 | 4,628 |

Each ray is sampled every 0.5 native voxel. We smooth at σ = 0.65 native voxel and require a peak of at least 90 with a low run of at least three samples toward each flank. The peak must be at least six voxels from both endpoints. The intensity thresholds are empirical. The source CT is trilinearly interpolated and saved at half precision before smoothing. Only positive samples inside the gap count as a valid profile.

## Clearance and interior checks

1. Screen vertices on the review mesh with peak threshold 90, low threshold 50 and tolerance four. Require five voxels of depth clearance to each boundary and more than four voxels of Euclidean clearance from the registered triangles of w044 through w048. Four passing corners give 5,930 complete quads.
2. Check both triangles of each quad against **all 37 registered winding meshes** from w023 to w059. The distance at the triangle centroid minus its furthest vertex radius is a lower bound over the whole triangle. Subdivide uncertain triangles into four, up to four levels. Reject proven contacts and unresolved cases. **5,900 quads, 2.302 cm²**, survive. This applies only to the named meshes, with no search over every other segmentation.
3. For each triangle sample its 16 equal-area subtriangle centroids. Recast from the proposed point toward the two flanks and measure the fine CT again. Of 188,800 locations, 188,640 have complete profiles. Missing samples fail. The optional flank check also requires smoothed intensity ≥90 within three voxels of both boundary intersections.

| Required per quad | Quads | Area cm² | Components | Largest mm² |
|---|---:|---:|---:|---:|
| 32/32 interior hits | 2,698 | 1.03775 | 746 | 4.390 |
| 32/32 including flanks | 1,232 | 0.48189 | 529 | 2.257 |
| 24/32 including flanks | 3,902 | 1.52428 | 669 | 24.736 |
| 32/32 including flanks, tolerance 2.4 | 266 | 0.10288 | 194 | 0.222 |

Rows overlap. The tighter tolerance is a sensitivity test. It provides no bound on registration error.

## Both scans inside a selected patch

We selected the **largest connected component after the clearance screen**, inside a fixed 64 × 52 cell window on w045. It contains 811 original quads. It was chosen using the fine scan itself. We subdivide the footprint into 8 × 8 sample positions per original cell and project rays through the original review triangles. There are 51,832 comparable positions out of 51,904. Both acquisitions have a qualifying separated peak near 44,943 of them.

For the area test each small cell must have four passing corners. Along its four edges we reject steps of six or more native voxels in 3D or changes above two voxels in signed peak displacement relative to the proposal. We measure the triangles between the retained sample centers. The outside half-step margins are omitted.

| Required support | Passing positions | Complete small cells | Total mm² | Largest component mm² |
|---|---:|---:|---:|---:|
| Fine CT | 49,452 | 34,440 | 21.286 | 7.778 |
| Both scans | 44,943 | 25,222 | 15.519 | 3.886 |
| Both, tolerance 2.4 | 29,611 | 14,153 | 8.631 | 0.869 |
| Both, including flanks | 39,003 | 19,350 | 12.023 | 1.434 |
| Both, flanks and no rival peak | 27,235 | 12,247 | 7.561 | 0.599 |

The two acquisitions use the same numerical thresholds. A rival is a second qualified peak separated from the selected one by at least six voxels in either scan. A single physical sheet can give multiple peaks. Two nearby sheets can look like one. The largest strictly screened component is only 0.60 mm². No area here is certified new or readable.

## Reproduce

From the repository root, run the [proposal](README.md) and build the two C++ helpers as below. Use the same cache for all steps. The scan blocks are substantial downloads. The second raw scan lives in the [open data bucket](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0139/volumes/20260413113053-1.129um-0.2m-59keV-masked.zarr/2/.zarray). The matrix in [fine.py](fine.py) is from the [PHerc. 139 physical audit](https://github.com/7jycwjmbfn-eng/pherc0139-physical-audit), file `20260413113053-to-20250728140407.json`. We invert it in ZYX and map moving native voxel centers to level 2 as `(p + 0.5) / 4 - 0.5`.

```bash
python3 -m pip install -r recto/flow/requirements.txt
python3 -m pip install requests Pillow
c++ -O3 -std=c++17 -fPIC -shared recto/winding/distance.cpp -o recto/winding/distance.so
c++ -O3 -std=c++17 -fPIC -shared recto/winding/crossing.cpp -o recto/winding/crossing.so
python3 -m recto.winding.fine 46 proposal raw-study --fetch cache --shift --patch
```

Add `--vc native` to include the [study controls](results.md). Omit `--patch` and use `--dense` for the whole-surface interior check alone. Omit both for the ray table only. For the other targets, run the [removal commands](README.md) on the development and test sets, then pass the directory for each target, for example `python3 -m recto.winding.fine 40 compared/40 raw-40 --fetch cache --vc native`.

In [fine.json](fine.json), `whole_faces` gives the number, area in cm², component count and largest component in cm² on the original intersection test. The `both_sides` count repeats the match after ±1.6 voxel axial perturbations. The interior arrays start with valid, matched and flank-supported counts. Following rows give test (1 for peak only, 2 including flanks), required samples, retained quads, cm², components, largest cm² and cells in the largest component. The patch arrays give positions, small cells, mm², components and largest mm².

[Sources and license](../../DATA_SOURCES.md)
