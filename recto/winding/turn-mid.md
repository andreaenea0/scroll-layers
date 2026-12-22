# Draw the spiral in the middle

Two end marks can sit at different heights. [Project both through the CT](turn_mid.py) to the middle of the reconstruction window using the shared XY motion field. Fit the [pitch-constrained spiral](turn.md) on that plane, where evidence from sections in both directions is available. Transport back to every requested section. Correct the small mismatch at the original endpoints, refine the contrast transition and preserve the endpoint trajectories through smoothing.

This addresses a failure in the [sensitivity test](turn.md#sensitivity). Choosing a different marked slice repeatedly produced self-contacts. In exploratory work on the same PHerc. 211 development strip we found that transporting the marks to the central plane first gave much more similar central contours. The choice of center, pitch and analysis window still matters. Small round-trip error is an internal consistency check and cannot establish sheet identity.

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
