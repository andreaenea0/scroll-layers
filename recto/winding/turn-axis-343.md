# Two marks on a different winding · PHerc. 343

[Fixed test and tables](turn_axis_343.py) · [Turn Axis](turn_axis.py) · [Turn Pair](turn_pair.py)

**Primary comparison.** Both marks lie at Z 10368. The outcome is the fraction of 47,580 eligible reference positions recovered within four native voxels. Three additional placements test marks on different slices of the same sheet. Each method gets the same CT, ordered mark pair and one whole turn plus the remaining angle, with 1,024 rays per revolution.

Require a strictly higher primary fraction than Turn Pair and at least 80% of these positions within four voxels. Record all four comparisons even if neither method reaches the target. We set these criteria after checking the mesh, CT availability and source hashes, before fitting either method here.

## Transfer result

**Both methods scored zero on the primary pair.** Neither passed the [fixed comparison](https://github.com/andreaenea0/scroll-layers/blob/d2d5e376f406d41cca9e9eeb58cc7e5d094ec6b7/recto/winding/turn-axis-343.md). With this geometry the two marks do not reliably select a continuous trace. The window includes all 540 raw CT blocks. See [the full measurements](turn-axis-343.json).

| Starting and ending Z | Eligible | Turn Axis hits | Turn Pair hits | Raw hits before rejection, Axis / Pair |
|---|---:|---:|---:|---:|
| 10368 / 10368 | 47,580 | 0 flagged | 0 flagged | 2,044 / 415 |
| 10272 / 10464 | 45,994 | 0 flagged | 0 flagged | 1,458 / 796 |
| 10464 / 10272 | 45,994 | 4,184 (9.10%) | 0 flagged | 4,184 / 461 |
| 10320 / 10416 | 17,446 | 0 flagged | 0 flagged | 1,077 / 956 |
| Pooled | 157,014 | 4,184 (2.66%) | 0 | 8,763 / 2,628 |

Turn Axis estimated a center of (5125.74, 4242.43) and an outward pitch of 23.27 voxels. Its nominal path gave 138 winding order warnings and 3,776 contact pairs. Even before rejection, only 4.30% of eligible positions were close to the reference. **The one unflagged result is also poor.** A clean contact check cannot prove the path stayed on the correct sheet. Use extra guidance and inspect the section views.

## Selection and scoring

We chose this public segment by inspecting its geometry. A continuous region spans more than one revolution on every evaluated Z slice. The known mesh informed the window, simulated marks and scoring coordinates. The reconstruction methods were unchanged from PHerc. 211. This tests geometric transfer to one selected strip on another scroll. It cannot establish an ink reading or general performance across papyri.

- Reverse the mesh rows so native Z increases. Sample columns 328 through 11 in descending steps of 0.2 for clockwise travel with Y down. At Z 10272 through 10464 in steps of four, all 49 × 1,586 positions are defined. The reference spans 1.254–1.261 revolutions around the scoring center.
- The [same scorer as on PHerc. 211](turn_211.py) finds the nearest output segment in the same XY plane among segments whose angular midpoints lie within a quarter turn of the sample. Unwrap angles around (4944, 4352). This center is for scoring only. The solver receives the complete rectangular CT window with no reference mask.
- A hit requires distance ≤4 voxels. Include only samples at least 40 voxels in Z from **both** marked planes. A failed fit, missing angular sector, winding order warning, segment contact or local orientation flag gives zero credited hits while retaining every eligible position. Raw distances for scored grids remain available under `away`. The top-level `hits` within each method record includes the rejection rule.
- The primary pair uses 10368 / 10368. The other pairs use 10272 / 10464, 10464 / 10272 and 10320 / 10416. Pooling all four gives 157,014 repeated positions. Cases overlap and share one motion field. Turn Pair assumes roughly opposite marks, an assumption this quarter-turn remainder stresses.

## Reproduce

Use Python 3.11+ with NumPy, SciPy, OpenCV and tifffile. From the [Vesuvius Challenge open bucket](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/index.html#PHerc0343/), use the exact `MESH` and `VOLUME` keys in [the script](turn_axis_343.py).

1. Place the three TIFFs from `MESH` at `cache/343/mesh/{x,y,z}.tif`. The script checks their SHA-256 digests.
2. Place the level-zero CT files from `VOLUME/Z/Y/X` at `cache/343/raw/Z/Y/X` with integer chunk indices Z 80–81, Y 26–40 and X 30–47 inclusive. Each file contains 128³ unsigned bytes in ZYX order. The 540 files total 1,080 MiB. The XY window is [3840, 6144) × [3328, 5248) with 32 voxels of additional Z context on either side.
3. Run from the repository root. The [fetch command](turn_axis_343_fetch.py) handles steps 1 and 2, checks existing inputs and verifies the raw digest.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -m recto.winding.turn_axis_343_fetch cache/343
python3 -m recto.winding.turn_axis_343 --geometry-only cache/343
python3 -m recto.winding.turn_axis_343 cache/343 > results-343.json
python3 -m recto.winding.turn_axis_343 --table results-343.json
```

The raw digest in this test is `2b222de044e986d3d858b7c469b5aa427cbcdf211ac6b93ab6c42011983d13eb`. The report includes a `raw_sha256` digest of the concatenated blocks in ascending Z, Y, X order, with X changing fastest. Pass that digest with `--expect-raw` to verify another copy before fitting.

Credit to the Vesuvius Challenge for PHerc. 343 volume `20250521140437` at 8.64 µm and public segment `20261007213123-concat_w047-w048_R5B2_z9500-11000`. See [Erwin Nieuwlaar’s work on the joined surface](https://github.com/Nieuwlaar/pherc343-first-letters). This comparison uses the open bucket version. Our numerical derivatives are [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). [Source terms and attribution](../../DATA_SOURCES.md).
