# Two endpoints and a winding pitch

On one PHerc. 211 development strip we recovered a **2.17 cm²** TIFXYZ review surface using two endpoints on one XY plane, a winding center, turn count, search box, bright side and layer spacing. Away from this plane **108,181 of 122,778** reference locations were within four voxels. Without spacing constraints the trace doubled back onto the same layer and reached only **48,134**. **Changing the guide plane led to self-contacts in three of four trials.** [Transporting the two marks to the middle first](turn-mid.md#results-on-pherc-211) removed the detected contacts across 121 height combinations on this same strip. Use this experiment to study where the winding assumption helps. Inspect the entire result in the CT.

[Solver](turn.py) · [Replay](turn_211.py) · [All measurements](turn-211.json) · [Sensitivity test](turn_probe.py) · [Free-form local alternative](geodesic.md)

## Why the two extra constraints matter

When a sheet winds more than once, a strong CT edge is often available on multiple turns. The cheaper path can follow exactly the same material twice. With +Y down we trace clockwise from the first mark through one complete revolution plus the angle to the second. At the first mark we estimate where the material should be one turn **later**. At the second we estimate where it should be one turn **earlier**. We divide the normal spacing by the absolute radial projection of the CT normal, clipped below at 0.15. This predicts two other radii without asking for two other points.

We compute a [motion-aligned CT field](geodesic.md), then search radius as a function of angle with one state per voxel. The search penalizes disagreement with the local tangent, poor edge contrast, changes of direction and length. It keeps one arriving slope at each radius, an approximation. The four constraints fix the two endpoints and the two predicted radii. For the main run the latter were 418 and 884 voxels. We resample at about four voxels, transport the guide to other XY sections and adjust the contrast edge as in Geodesic.

This assumes that the same winding center works throughout the marked section and the arc advances in angle. A fold or missed turn can violate both assumptions. A nonpositive gap between two passes, opposing normals or triangles, or a segment contact requires review. There is no global guarantee of sheet identity.

## Reproduce

Use the [PHerc. 211 inputs and dependencies](folio-211.md#reproduce), including OpenCV and the public 9.362 µm scan 20250821151803, segment 20261028201525-crop1711-lines123-v9. Review the [data licenses](../../DATA_SOURCES.md). Run at the repository root. Omit the weight option for geometry alone.

```sh
export OPENBLAS_NUM_THREADS=1
python3 -m unittest recto.winding.test_turn
python3 -m recto.winding.folio_inputs cache/211 --fetch
python3 -m recto.winding.turn_211 cache/211 trial2 --weights cache/argus-v3.pth
python3 -m recto.winding.turn_probe cache/211
```

For the fit alone supply two X,Y,Z rows without a header, in tracing order. Any new scan needs the same native uint8 ZYX format and [margins](geodesic.md#local-use). Set a positive pitch to wind inward and a negative pitch to wind outward. Pitch zero removes both adjacent-turn constraints. Give a new output directory.

```sh
python3 -m recto.winding.turn cache/211/local.zarr trial2/ends.csv review.tifxyz \
    --range-z 8608 9024 --xy-box 2176 2816 4480 4352 --volume-id 20250821151803 \
    --center 3400 3660 --radii 158 1120 --pitch 20 --turns 1 --rays 1024 --bright-side left
```

## PHerc. 211 development comparison

The simulated endpoints are the two outermost marks in [the ten-mark test](geodesic.md), at Z 8816. We studied the full public reference while choosing these settings, including the center, number of turns, radial range, pitch, path costs and angular resolution. The 468-block corridor also used the known geometry. The two-mark fits receive only CT, the endpoints and those settings. The ten-mark method uses the same CT, with additional guide points and no winding model.

To score **all three methods on the same footing**, we compare the reconstructed polyline to reference positions at the same Z. Restrict candidate segment midpoints to within a quarter turn in unwrapped angle. This keeps a close pass one full turn away from earning a hit. It is less restrictive than the short guide intervals used in the original ten-mark comparison. That is why the ten-mark score here differs from its original 82.06%. Neither metric can exclude a local sheet switch.

Method | Within 2 / 4 / 8 at least 40 away | Within 4 | Within 4 at least 160 away | Mean error at least 40 away | Contact pairs
---|---:|---:|---:|---:|---:
Two marks, free spacing | 35,811 / 48,134 / 52,931 | 39.20% | 37.18% | 20.48 | 17,067
Two marks, pitch 20 | 84,283 / 108,181 / 117,200 | **88.11%** | **80.47%** | **2.13** | 0
Ten marks, local chords | 78,269 / 101,735 / 111,555 | 82.86% | 74.76% | 3.11 | 0

Denominators are 122,778 and 37,043. The pitch-constrained grid has 105 × 1,477 vertices, maximum edge 7.32 voxels and zero nonadjacent segment contacts across 417 integer XY sections. All three kept the supplied points and recorded zero opposing neighbors or opposing triangles. The free-spacing trace had 315 guide order warnings and contacts on every section. It is included as a failure.

### Published ink predictions

Render each surface with Argus v3, then compare to [three already published predictions](folio-211.md) using the same angular correspondence for each. Pearson correlations use 119,768 interior samples and the subset of 92,959 also at least 40 voxels from the marked plane.

Method | Argus v3 | Reader v4 | S43 20k
---|---:|---:|---:
Free spacing | 0.47095 / 0.43695 | 0.41293 / 0.37236 | 0.31178 / 0.29630
Pitch 20 | 0.82801 / 0.81512 | 0.68231 / 0.68332 | 0.47866 / 0.47211
Ten marks | 0.81180 / 0.79157 | 0.66306 / 0.65359 | 0.48026 / 0.46919

The S43 overall correlation is slightly lower with the two-mark pitch constraint than with ten marks. Argus shares a reader with the rendering. These tests establish neither new text nor human reading accuracy.

[Project the marks to the middle plane](turn-mid.md) when the endpoint heights differ.

## Sensitivity

Keep the rest of the reconstruction fixed. Shift the chosen center in X or Y, adjust pitch, or take the two endpoints at a different Z from the same reference columns. We use the original scoring center throughout, and score at least 40 voxels away from the actual guide.

Guide Z | ΔX | ΔY | Pitch | Within 4 / eligible | Rate | Contact pairs
---:|---:|---:|---:|---:|---:|---:
8816 | 0 | 0 | 20 | 108,181 / 122,778 | 88.11% | 0
8816 | 0 | 0 | 18 | 108,112 / 122,778 | 88.05% | 0
8816 | 0 | 0 | 22 | 108,240 / 122,778 | 88.16% | 0
8816 | 24 | 0 | 20 | 96,892 / 122,778 | 78.92% | 0
8816 | -24 | 0 | 20 | 81,878 / 122,778 | 66.69% | 27,229
8816 | 0 | 24 | 20 | 108,418 / 122,778 | 88.30% | 0
8816 | 0 | -24 | 20 | 105,414 / 122,778 | 85.86% | 0
8648 | 0 | 0 | 20 | 43,754 / 122,778 | 35.64% | 29,237
8732 | 0 | 0 | 20 | 68,359 / 122,778 | 55.68% | 0
8900 | 0 | 0 | 20 | 83,066 / 122,787 | 67.65% | 11,240
8984 | 0 | 0 | 20 | 54,150 / 123,039 | 44.01% | 7,242

The nominal pitch tolerates a small error here. The choice of center and marked slice matters much more. At Z 8732 no contacts were detected and the within-four rate still fell to 55.68%. A clean contact report alone cannot certify this reconstruction.
