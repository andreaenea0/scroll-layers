# Sampling, metrics and checks

Both secondary evaluations in the [plan](../evidence/plan.json) use a
single call to the CT solver per start. Neither scroll group appears
in the plan's six development or seven primary evaluation scrolls. The
common input is seven XYZ points, 60 voxels apart along a curve, and an
advance vector at each point. Coordinates refer to native voxels. CT
arrays use ZYX order. The straight control linearly interpolates the
points and directions to 19 columns, normalizes each direction and moves
20 voxels per row, adding 12 rows to the seed. It uses no CT.

## Observation support

For the uncompressed masked native arrays the standard `trace` rule
treats a zero as unavailable. It checks all contributing trilinear
samples along a 15-position normal and tests tangentially averaged
contrast. For the standardized PHercParis4 array an actual measured
intensity can be zero. The Paris adapter uses `trace_observed` and
marks only those 128³ blocks that were present, checked against
[the compressed block fingerprints](paris-blocks.json) and decoded.
We assume those blocks are observed throughout their in-bounds portion.
This would be inappropriate for a volume masked *within* a block.

The adapter requires the same 15-position normal to lie in the observation
mask. The center must be positive and at least eight samples must be
positive. Local smoothed peak-to-peak intensity must reach four grayscale
units. Both paths sample a 5 × 5 lattice in each prospective bilinear
cell to catch gaps between vertices. A lattice cannot exclude every
possible subcell gap. Reference labels never enter either mask. These
checks address missing CT, without determining sheet identity.

The plan fixed the inputs before the first run. The updated support
checks and the Paris adapter were developed afterwards. The original
and updated Paris scores match, including the individual categories.
To reproduce the rejected zero-as-fill variant, replace the call to
`trace_observed(image.image, verified_support(image), seed, advance,`
in `validation/predict.py` with `trace(image.image, seed, advance,`
and use a separate work directory without `--verify`.

## PHercParis4

The two 256³ NRRD masks have adjacent X ranges. Their payloads reshape
in C order as XYZ. Join along X, transpose to ZYX and use the XYZ origin
(4048, 2000, 1744). The labels have been harmonized across cube boundaries.
The [source notes](SOURCES.md) mention removal of some small components.

Visit local Z from 12 to 48 in steps of four, then from 240 down to 208
in steps of four. For each positive ID, skeletonize its mask on this one
plane. Take the largest eight-connected component and use two weighted
shortest-path searches to obtain a long path. Smooth its XY coordinates
with a Gaussian of standard deviation two samples. Place seven points
along the central 360 voxels of arc. All seven rounded positions must have
the target ID and neighboring points must be at least 35 voxels apart.
Keep the first eligible path per ID. Advance along positive or negative
Z toward the interior.

The 84 stations are the Cartesian product of six nominal advances
(90 through 190) and 14 lateral positions (50 through 310), both at
20-voxel intervals. On the 37-column trace require all six vertices
of the two adjacent quads. Sample halfway along their shared edge.
On the 19-column control use the mean of the four corners. Record each
station in exactly one category.

1. Missing if any required vertex is absent.
2. Short if signed Z displacement from the seed is below 60 voxels.
3. Outside if the nearest voxel falls outside the annotated cubes.
4. Otherwise, target ID, other positive ID or zero (background).

The planned sensitivity check keeps columns 0, 2, …, 36 and scores
coarse face centers. Requiring all six original vertices as well is
an additional diagnostic. It separates changes in sample location from
changes in the validity mask. Both the five-plane checks and the selected
pair of intersections were exploratory, after scoring. The aggregate
check uses each segment's own midpoint. The selected pair uses the same
five axial sections for both segments.

The 7.91 µm scan falls just outside the primary 8–10 µm band. We checked
registration by comparing 245,760 overlapping native CT voxels with a
companion NRRD. Pearson correlation was 0.97262, versus 0.06952 after
exchanging Y and Z. Among 11,304 neighboring pairs across the cube seam
with two positive labels, 11,030 had the same ID. A neighboring voxel
can legitimately belong to another sheet.

## PHerc0841 and PHerc0009B

The TIFXYZ files have nominal pitch 20. Visit 23 × 23 vertex windows
at stride 12, starting at index 1 along each axis. Reject absent or
nonpositive coordinates, edges shorter than 8 voxels and diagonals at
least 54 voxels long. The SHA-256 digest of the fixed string
`official-01/{scroll}/{row}/{column}` determines rotation (first byte
modulo four quarter-turns) and sort order. Require at least 360 voxels of
arc on oriented row 1 starting at column 2. In digest order, keep the
first 12 windows per scroll whose bounding boxes have a gap greater than
128 voxels along at least one axis from every earlier selection. CT input
halos can still overlap.

Only oriented rows 0 and 1 supply the prompt. Sample row 1 by arc length
and interpolate the row-to-row displacement at the same parameters.
For scoring, subdivide every bilinear cell into 10 × 10 subcells without
moving the surface. The interpolated points provide a denser numerical
representation, with no increase in independent annotation count.

The [geometric metric](../bench/metric.py) measures 576 forward queries
per start. At each of 36 lateral distances from 40 to 320 and 16 forward
distances from 80 to 200, count a hit when distance is at most 4 voxels
and oriented normal cosine is at least 0.8. Coverage includes stopped
starts. Reverse precision uses the same thresholds at predicted face
centers in the nominal scoring band. Average reverse hit fractions over
starts returning central faces, then weight scrolls equally. Pool distant
faces (distance at least 8 voxels) over all predicted central faces.
The decimated mesh row is a post hoc comparison of sampling density.

[Native scores](native.json) give each method's counts and fractions by
start and scroll. `within` drops the normal condition. `early` uses depths
24–72, `late` uses 160–200 and `missed` counts forward distances of at least
8 as a fraction of the central queries. `reverse`, `off` and `predicted`
are central face counts. `bad` counts nonpositive corner Jacobians by face
across the entire grid. `quads` counts all valid faces. `steps` counts
output rows after the seed, including masked rows.

For [registration](registration.json), one native CT block near depth
120 on the first start per scroll was sampled at five offsets along
grid normals. The largest mean intensity occurred at 0 voxels on
PHerc0841 and −4 on PHerc0009B. Both meshes stayed at their published
positions. Bright material need not coincide with a recto surface.
