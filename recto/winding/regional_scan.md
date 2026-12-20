# Is there material beyond the published part of w050?

[Reconstruct the partial layer](regional.md) · [Measured counts](regional_scan.json) · [Analysis code](regional_scan.py) · [Sources](../../DATA_SOURCES.md)

The [regional fit](regional.py) predicts 17.33 cm². Of these, **3.39 cm²** pass a geometric separation check against 38 public meshes registered to the PHerc. 139 T2 volume. At 4,704 of 9,737 comparable positions in this area, both the original and the January CT have an internal band of material close to the fitted surface. That is 152 more matches than a local peak choice on those rays. Stricter peak and flank checks leave small disconnected pieces.

**This is an area for inspection.** Neither a distance from old work nor the presence of material resolves winding identity. Some pieces may belong to a different layer, a loose fragment or a region covered by data outside this inventory.

## Exclude overlap

The two flanks and the public M7 volume are the only reconstruction inputs. We compared the result with w023–w059 and one additional registered grid in the same T2 frame. The [mesh manifest](inputs.json) and [extra key and digest](regional_scan.py) specify the inventory.

1. For a fitted vertex, require a crossing of the proposal between the flanks and no crossing of w050 even after extending the segment by 10 voxels at each end. This leaves 12,063 points.
2. Require a nearest-triangle distance above 32 native voxels to w050 and above 4 to each of the other 37 grids. This leaves 10,125 points, forming 9,265 complete cells.
3. For each triangle subtract its bounding radius from the centroid's distance to each surface. This lower-bounds the distance everywhere on that triangle. Subdivide uncertain triangles into four, up to four times. Reject an entire cell if either triangle fails or remains unresolved.

The surviving 8,945 cells cover **3.39028 cm²**, of which 2.73960 cm² lie in the largest edge-connected group. The margins apply to the registered triangle meshes in the data. Registration error and missed contacts in the underlying material remain possible.

## Compare the same locations on raw CT

The remaining quads touch 9,738 distinct grid vertices. For each input ray at those vertices we test the crossing of each method between the same two flanks. A miss or an absent crossing contributes zero. The test locations come from the selected fit, so these numbers measure **support inside its proposed extension**. Use the [full grid comparisons](regional.md) to compare methods independently of that selection.

| Method | July + January, of 9,737 | July + April, of 970 | July + January in published region, of 38,220 |
|---|---:|---:|---:|
| Midpoint | 3,909 | 316 | 13,457 |
| Local peaks | 4,552 | 404 | 15,701 |
| VC3D from w049 | 3,207 | 277 | 11,043 |
| VC3D from w051 | 4,112 | 319 | 14,272 |
| Selected fit | 4,704 | 418 | 15,983 |

July is the 9.362 µm base scan. January and April are different acquisitions of the same scroll. They share the registration frame, and the public w050 is available in the January frame as well. April covers only a small fraction of the area. The last column uses rays that meet the proposal and intersect the published w050 in the extended interval. It does not impose the exterior separation screen.

A hit requires a peak of at least 90 after Gaussian smoothing with σ = 0.65 base voxel, at least 6 voxels from each end, with a valley below 65 at least 1.5 voxels wide toward both ends. In each acquisition a qualifying peak must be within 4 voxels of the candidate. Peaks can differ between scans. Neighboring profiles are correlated.

## Where does support break?

Here each cell must pass at **all four corners** in July and January. No CT condition is imposed on the interior of a cell. The full-triangle bound above applies to geometry alone.

| Condition | Cells | cm² | Components | Largest mm² |
|---|---:|---:|---:|---:|
| Comparable in both | 8,941 | 3.38876 | 23 | 273.808 |
| Both have a peak, valleys below 65 | 1,388 | 0.53620 | 261 | 5.506 |
| Both have a peak, valleys below 50 | 884 | 0.34467 | 177 | 5.083 |
| Below 50 and peak positions agree within 2 | 631 | 0.24905 | 157 | 2.545 |
| Below 50, flanks present and no distant rival | 32 | 0.01243 | 21 | 0.266 |
| All of the preceding conditions | 28 | 0.01095 | 18 | 0.266 |

The flank test requires intensity at least 90 within three voxels of both ends in both scans. A rival is another qualifying peak at least six voxels from the chosen peak. The strictest rule leaves just 28 cells in 18 pieces. In the April overlap, 95 cells pass the first peak check and none pass the strictest one. The data support checking the individual patches. They do not establish a continuous sheet.

## Reproduce

From the repository root, using the [regional setup](regional.md) and its compiled distance library, run the following. The raw volumes require substantial disk and bandwidth. The January check checks over 18,000 blocks across nine batches, with cache reuse. Use a persistent cache.

```bash
python3 -m pip install requests
c++ -O3 -std=c++17 -fPIC -shared recto/winding/crossing.cpp -o recto/winding/crossing.so
python3 -m recto.winding.regional_scan scan.json --fetch cache --april
```

Add `--vc native` to include the [native controls](regional.md). Omit `--april` for July and January alone. The code uses the released inverse thin-plate coefficients for January, evaluates the transformed endpoints and interpolates along each ray at half-voxel intervals. January uses level 1 at 4.798 µm. April uses the [same mapping](fine.md) as the w046 test at 4.516 µm. Level coordinates follow `(x + 0.5) / factor - 0.5`. We exclude zero samples between the two flanks from the comparison.

In [the numerical record](regional_scan.json), each profile method gives its number of available crossings and its matching count. Cell summaries give count, cm², component count, maximum component cm² and number of cells in that component. Subdivision rows give depth, triangles under test, failing centroids, resolved good cells and triangles awaiting subdivision.
