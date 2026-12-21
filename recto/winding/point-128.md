# Trace one native 128³ CT cube from one point

[Open the local browser tool](point-web.md) · [Interactive corrections](point-marks-results.md)

[Point Patch](point-patch.md) can now use a single native 128³ chunk. This version runs in JavaScript, with no neural network. It takes only the raw CT bytes and an integer point on the desired layer. It returns a 32 × 32 regular grid in **native cube coordinates**. Check any extrapolation near a tear, boundary or bend. An edge bound constrains slopes and cannot establish sheet identity.

[Results on all eight cubes](point-128-results.md)

## Use the model

```js
import {trace} from "./recto/winding/point_128.mjs";
const surface = trace(ct, [z, y, x]);
```

Supply a contiguous Uint8Array of 128³ elements in row-major ZYX order. Leave a margin of seven voxels around the point. The output has separate row-major `x`, `y`, `z` float32 arrays. Translate by the original scan offset before importing into a full scan. Grid spacing is four voxels in the selected projection plane. The patch can cover a location that contains no material. Use the result as a starting surface for review.

[Source](point_128.mjs) · [Evaluation](point_128_test.mjs)

## Fixed transfer test

Use the [sample cubes of Kaymue-commits' Open 3D Ink Labels](https://github.com/Kaymue-commits/vesuvius-open-3d-ink-9um/tree/a6a2fde03cc93919e2978b3aa48a00f935891a20/data/samples). Use the two native S3 examples of each of PHerc. 9B, 139, 500P2 and 814. Exclude PHerc. 1667 due to differing source terms. The author mapped the organizer's 20260918 labels to native voxels using the half-cell convention of [Villa #2877](https://github.com/ScrollPrize/villa/pull/2877). The masks can include pseudo-labels and reprojection errors. These eight examples are small and selected. They cannot establish general performance across a volume.

**Development.** The two PHerc. 9B examples were used to develop this version. We have inspected the input sizes, masks, ranges, seed coordinates and counts on the other six. We have used these scrolls in other work. No surface scores from this comparison have been calculated on the six at plan time. This test is separate from the 145³ One Point comparison.

1. Choose the supported **non-ink** voxel nearest (63.5, 63.5, 63.5). Break ties by the first ZYX index. Only the location enters tracing. Score all supported voxels at Euclidean distances 16 through 56 inclusive from the seed. Repeat the counts on marked ink only, and on all support at distances 40 through 56.
2. All methods use the same local CT orientation. Take the top eigenvector of the 15³ neighborhood gradient covariance by power iteration. Swap the axis with the largest absolute component into the depth dimension. Fit through the same mark. A tangent plane and two paths based on [Zeel Patel's One Point](https://github.com/Kapersky1337/one-point/tree/ba6eef2164b5d771637525a1cb017091282730b9) are the controls. Our JavaScript adaptation uses the published Gaussian settings, cost, step and row updates. It samples the available 128³ extent instead of a centered 145³ window. Floating-point order differs. The controls retain their original smoothing and may move off the seed. This is a new benchmark using a port.
3. For Point Patch, pool CT slopes on the half-resolution lattice and reconcile both spatial derivatives with one surface by a cosine-domain solve. Resample the derivatives on the current surface during twelve passes. Align the local density profile to the seed neighborhood, then enforce a 2.22-voxel height bound per two-voxel step and the exact central constraint.
4. Use a common 32 × 32 projected grid at four-voxel pitch, phased to include the mark. Use the diagonal from top left to bottom right of each cell. Measure true point-to-triangle distance, including faces and edges, for all triangles that could lie within eight voxels. Anything farther counts as a miss.
5. **Primary.** For each of the three remaining scrolls pool its two cubes, then average the three fractions of supported points within two voxels with equal scroll weights. Require Point Patch to beat every control. Also report each cube separately, all pooled counts, within one and four voxels, farther than eight, and within two after excluding any cell with a side longer than six. Keep the same denominator. Report ink results separately. The sparse support does not penalize surplus area or identify every wrong sheet.

On PHerc. 9B the new method reached 418/587 within two against 354 for the joint path. It lost the first cube 186 to 210 and won the second 232 to 144. The full set of label locations is used for evaluation only after estimating each surface.

## Reproduce

Use Node.js 22 or later. Put only the eight eligible NPZ files in a directory of your choice. The evaluator checks the pinned Git object IDs. For example, from the repository root in a POSIX shell with curl and Node installed, use a new directory.

```sh
node recto/winding/point_128_test.mjs --test
mkdir samples128
base=https://raw.githubusercontent.com/Kaymue-commits/vesuvius-open-3d-ink-9um/a6a2fde03cc93919e2978b3aa48a00f935891a20/data/samples
for name in 0009B_c54_34_33 0009B_c56_31_27 0139_c26_22_17 0139_c29_20_30 \
            0500P2_c40_14_11 0500P2_c45_15_15 0814_c29_26_13 0814_c30_29_15
do
    curl -fsSL "$base/PHerc$name.npz" -o "samples128/PHerc$name.npz"
done
node recto/winding/point_128_test.mjs samples128 first
node recto/winding/point_128_test.mjs samples128 rest
```

Each score array gives the denominator, counts within 1, 2 and 4, count over 8, then count within 2 using only cells with short sides. The last three fields of each method give the number of grid edges longer than six, the longest edge in voxels, and the absolute depth error at the seed.

Credit Kaymue-commits, the Vesuvius Challenge scan and annotation teams, C. Thomas and S. Chicoineau, and Zeel Patel. The controls adapt Patel's [MIT-licensed tracker](one-point-license.md). The original code is MIT. Sample data and derived measurements remain [CC BY-NC 4.0](https://github.com/Kaymue-commits/vesuvius-open-3d-ink-9um/blob/a6a2fde03cc93919e2978b3aa48a00f935891a20/DATA_LICENSE.md).
