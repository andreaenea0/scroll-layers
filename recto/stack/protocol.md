# Three simultaneous missing sheets

This document and the accompanying solver precede the three-sheet test runs listed below. The question is whether **both surviving boundaries and the order of the missing surfaces** make the central sheet easier to recover than using equal spacing, local M7 alone, or repeated VC3D neighbor growth.

## Task

Given two registered TIFXYZ grids, a public M7 volume and an explicit request for three intervening sheets, output three proposed meshes in the scan frame. The count is supplied to the solver. No intermediate surface coordinates, winding count model, raw CT, Lasagna predictions, ink labels or reference images enter this fit. Keep the prediction and grading commands separate.

- The main transfer test is **PHerc. 1447, w058 to w062, target w060**. The first and third outputs have no numbered references here. Score only the central one. The [input manifest](1447.json) fixes the public S3 sources and hashes.
- The six PHerc. 139 tests are **23–27, 31–35, 34–38, 40–44, 51–55 and 55–59**. Their central targets are **25, 33, 36, 42, 53 and 57**. Report all three ranks for each interval, including the portions near shared interval boundaries. Use the [registered T2 manifest](../winding/inputs.json). The primary PHerc. 139 summary averages the six central fractions equally. Also show the average of all 18 fractions.
- Development used PHerc. 139 intervals 27–31, 37–41 and 48–52. These include difficult cases where a reference covers only a small part of the predicted region. Keep development separate.

This is a new prediction task on public geometry. We have already used the meshes for other purposes. For example, we have inspected w060 on PHerc. 1447 and used it as an input to two **single-sheet** runs. We have also seen public diagnostics on two named w060 sites, measured the CT and sampled other model outputs around the mesh. No three-sheet result on that scroll informed the choice of parameters. The targets are withheld from the reconstruction command alone. Results are correlated within each scroll.

## Decisions fixed for the test

Use the version of `recto/stack` in the commit that introduces this file. Bound each ray by the first grid and its computed intersection with the second. Use all active rays of span greater than four and below 160 native voxels. Record the fraction with at least three interior M7 peaks using the [single-sheet definition](../winding/protocol.md). Report a warning when this fraction falls below half. This flag concerns the supplied count. It does **not** remove any test or condition the requested three-sheet fit.

Save all three proposed grids and both controls before loading the reference for scoring. If no candidate survives on an interval, score zero recall there. For missing input files or a failed external command, record the affected method and rerun with the same parameters if possible. Keep unresolved failures visible. Do not rank methods on unequal subsets without naming the omissions.

## Metrics and controls

The primary score is the fraction of all valid target vertices within **two native voxels** of a triangle of the proposed surface. We count the full mesh, including vertices outside the common footprint. For the central problem compare with the 50% depth and the best local M7 voxel with a quadratic penalty of 60 at 11.5% of the gap from the midpoint. The local rule searches every interior sample at least five voxels from the flanks, independently for each requested rank. It can select the same peak twice. For other ranks the prior centers are 25% and 75%.

Run the [VC3D control](vc.py) from the inner grid outward and the outer grid inward for three steps, passing each raw output to the next step. Use single-threaded `gen_neighbor`, seed zero, fill enabled, interpolation window 5, max distance 200, minimum clearance 4 and spike window 2. Use the complete M7 store for the same scan. Both directions take two steps to reach the central target. The two-flank methods have extra information compared to either one-sided control.

Report reverse vertex agreement, F1 and four-voxel coverage as secondary checks. Also estimate area agreement using the centroid of each triangle weighted by that triangle's physical area. This single-point quadrature is approximate. Isolated vertices have zero area. Each complete quad is split along its top-left to bottom-right diagonal. No cropping, phase alignment, rescaling, closest-of-three selection, tuning by scroll, or changes to the references. Two voxels are 17.28 µm on PHerc. 1447 and 18.724 µm on PHerc. 139.

## Scope

A match to a reference indicates geometric agreement with an existing mesh. It does not certify sheet identity, physical integrity of the joins, correctness of the supplied count, or legibility of any writing. The two outer proposals on PHerc. 1447 remain hypotheses. Comparisons with earlier one-sheet proposals and other models are exploratory.
