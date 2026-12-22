# Draw the spiral in the middle

Two end marks can sit at different heights. [Project both through the CT](turn_mid.py) to the middle of the reconstruction window using the shared XY motion field. Fit the [pitch-constrained spiral](turn.md) on that plane, where evidence from sections in both directions is available. Transport back to every requested section. Correct the small mismatch at the original endpoints, refine the contrast transition and preserve the endpoint trajectories through smoothing.

This addresses a failure in the [sensitivity test](turn.md#sensitivity). Choosing a different marked slice repeatedly produced self-contacts. In exploratory work on the same PHerc. 211 development strip we found that transporting the marks to the central plane first gave much more similar central contours. The choice of center, pitch and analysis window still matters. Small round-trip error is an internal consistency check and cannot establish sheet identity.

[Estimate winding geometry directly from the two opposite marks](turn-pair.md) when you know the turn count but lack a measured center and pitch.

## Local use

Follow [Turn setup](turn.md#reproduce). The syntax is the same. The two X,Y,Z rows now have independent Z values on the output lattice. Use a new directory and an XY box covering the full arc and its motion.

```sh
python3 -m unittest recto.winding.test_turn_mid
python3 -m recto.winding.turn_mid cache/211/local.zarr ends.csv review-mid.tifxyz \
    --range-z 8608 9024 --xy-box 2176 2816 4480 4352 --volume-id 20250821151803 \
    --center 3400 3660 --radii 158 1120 --pitch 20 --turns 1
```

For this example, take X and Y from the first and last marked columns of the public mesh at each chosen height. The earlier `trial2/ends.csv` also works as a special case. Review against original CT, especially at turns and near the end marks. The winding order and contact checks can miss jumps.

## Fixed endpoint sweep

We specify the following [development stress test](turn_mid_testbed.py) before evaluating the full 121 surfaces. At each end choose independently from eleven sections between Z 8608 and 9024. Use the same simulated endpoint columns 6 and 292, center, sparse scan, pitch, ray count and middle section Z 8816 throughout. Include every combination and all failures. Test with

```sh
python3 -m recto.winding.turn_mid_testbed cache/211
```

- Separate 11 equal-height and 110 different-height pairs. On both groups require a median of at least **80%** within four voxels at positions at least 40 voxels in Z from **both** marks, with no contact, order or orientation warnings on any output. Record failed fits as zero for the median. Count missing endpoints separately.
- Use the [same unwrapped-angle correspondence](turn.md#pherc-211-development-comparison). Report extrema, endpoint error, warning counts and rates on the five previously studied guide planes. Locations included in the away mask change with the marks. Also score the same complete reference positions on every run.
- These are highly dependent perturbations of one strip. They do not multiply its area or give independent examples. This is a geometry test with no additional ink-reading claims.

## Results on PHerc. 211

Both groups cleared the [specified targets](https://github.com/andreaenea0/scroll-layers/blob/9526a06dd72bf88df040adba0bf276263e431f30/recto/winding/turn-mid.md#fixed-endpoint-sweep). The worst away result across 121 reconstructions was **84.50%** within four voxels, for the pair Z 8776 and 8692. All marks were available. All 121 fits finished. The internal checks detected zero self-contact pairs, order warnings, opposing triangles or opposing neighbors. The largest error at a supplied point was zero at the recorded precision, and the maximum round trip through the motion field was 0.029 voxels.

[All 121 measurements](turn-mid-211.json) include absolute errors, the 95th percentile and counts within 2, 4 and 8 voxels. Each entry below gives the distribution across reconstructions. The common mask contains 149,967 valid reference samples. The away mask excludes locations less than 40 voxels in Z from either mark.

Marks | Mask | Pairs | Minimum within 4 | Median within 4 | Maximum within 4
---|---|---:|---:|---:|---:
Same height | Away | 11 | 85.53% | 87.63% | 88.92%
Different heights | Away | 110 | 84.50% | 87.34% | 90.39%
Same height | Common | 11 | 85.15% | 88.07% | 88.67%
Different heights | Common | 110 | 85.18% | 88.05% | 88.68%

### Returning to the five original guide sections

Here both endpoints are on the indicated section. The [original fit](turn.md#sensitivity) traces on that section. The new fit always traces at Z 8816, transports the surface back and applies endpoint corrections. Even at 8816 the correction and smoothing code paths differ slightly. Counts use identical away masks within each row.

Guide Z | Eligible | Original within 4 | New within 4 | Original contact pairs | New contact pairs
---:|---:|---:|---:|---:|---:
8648 | 122,778 | 43,754 (35.64%) | 106,516 (86.75%) | 29,237 | 0
8732 | 122,778 | 68,359 (55.68%) | 107,887 (87.87%) | 0 | 0
8816 | 122,778 | 108,181 (88.11%) | 108,215 (88.14%) | 0 | 0
8900 | 122,787 | 83,066 (67.65%) | 107,429 (87.49%) | 11,240 | 0
8984 | 123,039 | 54,150 (44.01%) | 108,601 (88.27%) | 7,242 | 0

The improvement is specific to varying mark height on this strip. Its middle plane was known to work in advance. We took both points from the public reference and kept the reference-informed winding geometry and window fixed. These trials test neither inexact clicks nor independent scrolls. A shift of the center by −24 voxels in X caused 27,229 contacts in the original comparison. This sweep does not resolve that sensitivity.
