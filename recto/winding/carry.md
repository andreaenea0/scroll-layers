# Carry a trace through the CT volume

When only one cross-section is clear, mark the sheet **in order on that one slice**. Carry estimates the movement of the papyrus in the CT volume and exports a TIFXYZ review surface above and below that slice. It needs no fitted mesh, ink reader or training set. [Folio](folio.md) works with two marked contours when both ends are available.

```sh
python3 -m recto.winding.carry cache/211/local.zarr trial211single/one.csv review.tifxyz \
    --range-z 8608 9024 --xy-box 2176 2816 4480 4352 --volume-id 20250821151803
```

The [example](#development-case) creates the scan and CSV. For another scroll use a native uint8 ZYX array (NPY or local Zarr), a **new** output directory and ordered X,Y,Z rows separated by commas without a header. Supply at least four marks. Mark bends densely. Give inclusive Z limits divisible by four, including the guide Z on that lattice. Keep 32 voxels of CT beyond each end. Give the XY box as X0 Y0 X1 Y1 with the upper bounds excluded, both extents divisible by four. Keep room for motion on all sides. Supply the original volume ID for review.

[Results on both scrolls](carry-results.md) · [Where long transport failed](carry-results.md#transfer-across-14-bands-of-pherc-1203)

## How it works

- [Trace the guide](folio.py) between adjacent marks using the CT and resample it at about four-voxel pitch. Estimate a [3D structure tensor](folio_field.py) in the surrounding volume.
- [Fit one shared XY velocity field](carry.py) on a 4 × 12 × 12 ZYX grid. Solve the local least-squares problem for the constraint `nx vx + ny vy = -nz` using pooled normal products. Estimate a broad prior, then fit smaller neighborhoods around it. This gives neighboring curves common motion where a parallel stack leaves displacement along the sheet ambiguous.
- Integrate both ways in four-voxel steps with a midpoint update. Relax samples toward uniform arclength along each transported polyline. Estimate the preferred contrast direction from the marked row. Taper the contrast correction near nonadjacent segment contacts and restore the marks exactly up to coordinate precision.
- The CLI rejects traces near the XY boundary and reports risky guide intervals, opposing local normals, opposing triangles and XY segment contacts on integer slices under bilinear interpolation. Check the report and inspect the whole result in CT. These checks can miss subvoxel crossings, folds between samples or switches to an adjacent sheet. There is no global topology guarantee.

[Matched controls](carry_controls.py) use the identical initial contour. Copy extrudes it unchanged. Normal integrates the local CT normal at the moving trace. Farnebäck uses image flow between successive Z planes. Both moving controls use the same arclength relaxation and contrast correction as Carry.

## Development case

Use the [PHerc. 211 setup](folio-211.md#reproduce) for data, attribution, weights and dependencies, including OpenCV. Use dedicated local directories.

```sh
python3 -m recto.winding.carry_211 cache/211 trial211single --weights cache/argus-v3.pth
```

[Replay](carry_211.py) with the weight option omitted for geometry only. We use 28 simulated marks at Z 8816, reusing column choices informed by the known bends of this strip. This is a heavily studied example. We also used longer runs here to investigate crossings. The sparse scan corridor was selected with the public geometry. No reference points at other heights are supplied to the transport methods. Compare to the same numbered sub-arc as in [Folio](folio-211.md). In development Carry reached **102,296 of 122,778** reference points at least 40 voxels from the guide within four voxels. Normal reached **103,191**, Farnebäck 92,249 and Copy 29,934. All four grids passed the 417 integer-slice contact checks here. Pointwise normals are a strong alternative.

## Fixed PHerc. 1203 check

We set this test before running these four methods on [the 14 known bands](folio-1203.md). Earlier methods used this material, including guide points at both ends. This tests single-guide transport across scrolls, with no claim that these are new data. Use the same input paths and dependencies as in [the paired trial](folio.md), then run

```sh
python3 -m recto.winding.carry_transfer local.zarr PHerc1203/segments/raw
```

- [Evaluate](carry_transfer.py) both directions of all 14 bands at Z 6400, 6848 and 7296 over 416 voxels each. Provide a single row of 25 XYZ marks every 64 voxels from X 2560 to 4096, at either end. The other end only enters selection and scoring. Keep the same CT, guide, initial trace and output spacing for all controls.
- **Primary test.** Pool the counts of eligible reference positions at least **280 voxels** from the marked row and require strictly more hits within **four voxels** for Carry than each control. Report the other outcomes regardless of which wins. The two directions are dependent.
- Score the nearest point of any usable XY segment of the transported contour at the same Z. Unlike the multi-turn case there are no fixed corresponding sub-arcs. Score no hit if there is no usable segment within tolerance. Both of a segment's endpoints must be at least 16 voxels inside the XY box before and after contrast correction. For this comparison we retain the supported parts of traces reaching the margin. The production CLI rejects the whole trace in that situation.
- Report two, four and eight voxels, including all rows at least 40 voxels away and the last eight rows (388 or more), plus boundary losses, contacts at the four-voxel output rows and local orientation warnings. Nearby geometry is a proxy for correct tracing. The public automatically grown surfaces are imperfect and cannot establish sheet identity.

[Open CT data and terms](../../DATA_SOURCES.md) · [PHerc. 211 sources and limitations](folio-211.md) · [PHerc. 1203 selection](folio_transfer.py)
