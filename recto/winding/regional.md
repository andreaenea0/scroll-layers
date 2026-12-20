# Trace a partial winding without filling the whole interval

[Run the one-sheet method](README.md) · [71 measured intervals](regional.json) · [Three CT acquisitions](regional_scan.md) · [Source and licenses](../../DATA_SOURCES.md)

In PHerc. 139, w049 and w051 enclose a distinct band over **part** of their common extent. A decision made on the full interval misses it. Among 104,260 active rays, 47,828 have an interior M7 peak that clears the prominence threshold. This gives 45.87%, below the 50% required by the [original rule](solver.py).

The optional [regional command](regional.py) looks for neighborhoods with local support. It gave three disconnected patches covering 17.33 cm². Against the partial published w050, the simplest way to trace inside that region reached **52.67% F1** at two voxels. Selecting the region matters more here than smoothing the fitted surface.

## Reconstruct in the 9.362 µm volume

```bash
python3 -m pip install -r recto/flow/requirements.txt
python3 -m recto.winding.regional 49 51 partial --fetch cache --local
```

Open `partial/regional.tifxyz` as a new layer in the working copy of volume `20250728140407`. The optional `partial/regional_local.tifxyz` uses the same candidate zone with a different depth rule. They are alternatives and overlap. The run reads w049, w051 and M7 only. The first run used 1,901 M7 chunks. The cache can be reused with `--offline cache`.

1. Inspect the part near the partial public surface and check both faces of the sheet in CT. The regional output has 47,638 vertices and 46,279 complete cells. The local variant has 47,562 vertices and 46,135 cells. Neither has a nonpositive triangle orientation relative to its seed grid in this test.
2. Keep the detached pieces separate. Rows 1–52 and columns 11–263 of the input grid contain a large disconnected component. The [three-scan check](regional_scan.md) tests whether material is present, leaving the connection to w050 unresolved.
3. For an adjacent-pair example try `49 50` with a different output path. The largest connected group covers 0.091 cm². This gives a report and no output mesh.

## What changes on w050

| Method | Recall | Precision | F1 | Predicted cm² |
|---|---:|---:|---:|---:|
| VC3D from w049 | 33.62 | 13.06 | 18.81 | 41.50 |
| VC3D from w051 | 35.34 | 10.04 | 15.64 | 56.45 |
| Midpoint | 32.24 | 14.61 | 20.11 | 35.39 |
| Local peaks | 55.64 | 26.93 | 36.30 | 35.83 |
| Forced fit | 53.93 | 26.09 | 35.16 | 35.54 |
| Selected midpoint | 30.25 | 28.59 | 29.40 | 17.22 |
| Selected local peaks | 52.82 | 52.52 | 52.67 | 17.37 |
| Selected fit | 51.17 | 50.76 | 50.97 | 17.33 |

All percentages use the two-voxel distance between vertices and the nearest triangle of a complete quad. Recall starts at the published grid, precision at the proposed grid. F1 is their harmonic mean. The public w050 has limited coverage. A prediction beyond it generally loses precision regardless of the visible material. The [separate CT check](regional_scan.md) examines this issue. A nearby surface can also score well if two sheets are pressed together.

**Data access differs.** Native VC3D uses one starting winding per direction. The other methods have both flanks. The full fit bypasses the old global gate. That gate would have declined the case. The local and midpoint variants use the common selected fit's vertex mask, then pass the same triangle checks. They isolate the effect of replacing depth estimates within this zone.

## All 35 middle meshes

These are development comparisons. We saw partial and problematic examples before fixing this rule. The 35 intervals overlap and include unusual references such as w041, w042, w045 and w046. We kept the earlier [fixed tests](results.md) separate.

| Method | Mean recall | Mean precision | Mean F1 |
|---|---:|---:|---:|
| Midpoint | 23.04 | 27.42 | 24.53 |
| Selected midpoint | 20.78 | 30.29 | 23.97 |
| Local peaks | 41.93 | 49.70 | 44.61 |
| Selected local peaks | 39.34 | 57.20 | 45.33 |
| Forced fit | 42.90 | 51.74 | 46.05 |
| Selected fit | 40.39 | 59.51 | 46.79 |

Selecting regions improved the forced fit's F1 on 20 of 35 surfaces. The mean gain is 0.75 points and recall fell by 2.51 points. Inside the selected zone the fitted depths beat local peaks on 32 of 35 surfaces. The losses are w046, w050 and w051. On the six exploratory VC3D comparisons, native growth from the inner side wins w041 and growth from the outer side wins w042. The control directions use [one step](../stack/vc.py) each.

| Reference | Forced fit | Selected fit | Local | Selected local | VC3D out | VC3D in |
|---|---:|---:|---:|---:|---:|---:|
| w024 | 55.35 | 57.62 | 54.01 | 56.19 | — | — |
| w025 | 54.97 | 57.53 | 52.80 | 55.27 | — | — |
| w026 | 55.21 | 56.94 | 53.35 | 54.92 | — | — |
| w027 | 57.22 | 59.16 | 56.47 | 58.41 | — | — |
| w028 | 60.63 | 63.42 | 58.59 | 61.31 | — | — |
| w029 | 60.74 | 63.22 | 59.33 | 61.76 | — | — |
| w030 | 63.88 | 66.72 | 62.79 | 65.64 | — | — |
| w031 | 54.77 | 56.08 | 52.55 | 54.13 | — | — |
| w032 | 55.17 | 56.05 | 54.24 | 55.07 | — | — |
| w033 | 50.83 | 48.52 | 50.54 | 48.07 | — | — |
| w034 | 35.07 | 31.89 | 33.18 | 30.38 | — | — |
| w035 | 37.52 | 37.04 | 37.43 | 36.09 | 13.80 | 32.95 |
| w036 | 45.75 | 44.88 | 42.76 | 41.90 | 25.10 | 41.62 |
| w037 | 52.34 | 51.12 | 49.15 | 47.51 | — | — |
| w038 | 53.24 | 53.40 | 49.04 | 49.04 | — | — |
| w039 | 56.27 | 57.41 | 54.53 | 55.66 | — | — |
| w040 | 57.48 | 58.87 | 55.30 | 56.60 | — | — |
| w041 | 11.76 | 9.31 | 10.10 | 8.31 | 24.73 | 7.39 |
| w042 | 13.60 | 12.24 | 13.30 | 10.92 | 5.88 | 35.07 |
| w043 | 55.31 | 55.42 | 52.57 | 52.90 | 28.49 | 34.04 |
| w044 | 54.95 | 55.49 | 52.50 | 53.00 | — | — |
| w045 | 9.76 | 13.70 | 9.12 | 12.96 | — | — |
| w046 | 8.12 | 8.10 | 8.86 | 8.83 | — | — |
| w047 | 27.31 | 27.23 | 26.37 | 26.05 | — | — |
| w048 | 57.45 | 58.03 | 56.57 | 57.27 | — | — |
| w049 | 26.87 | 25.66 | 26.36 | 25.19 | — | — |
| w050 | 35.16 | 50.97 | 36.30 | 52.67 | 18.81 | 15.64 |
| w051 | 28.46 | 27.12 | 29.16 | 27.67 | — | — |
| w052 | 59.59 | 59.85 | 59.05 | 59.45 | — | — |
| w053 | 57.71 | 57.58 | 56.89 | 57.15 | — | — |
| w054 | 47.00 | 45.98 | 45.11 | 44.10 | — | — |
| w055 | 47.00 | 45.94 | 45.34 | 44.32 | — | — |
| w056 | 50.86 | 51.01 | 49.01 | 49.11 | — | — |
| w057 | 55.16 | 55.03 | 52.25 | 52.10 | — | — |
| w058 | 59.08 | 59.25 | 56.56 | 56.76 | — | — |

Entries are two-voxel F1 in percent. A dash means no native comparison in this study. Each of the 35 targets has equal weight. In [regional.json](regional.json), the score arrays give recall, precision and F1 at two voxels, recall and precision at four, then predicted area in cm².

## How much extra review does this create?

On **11 of the 36** nominally adjacent pairs the local rule still produces a patch. The global rule accepts only 46–47. That interval follows [the known overlap](catalog.md) of w045 and w046. The other ten cases add 9.12 cm² of candidates. These are potential false alarms. Use this mode to investigate a suspected partial layer, with visual review.

| Adjacent pair | Selected cm² | Largest component cm² |
|---|---:|---:|
| 27–28 | 0.299 | 0.299 |
| 39–40 | 1.707 | 1.422 |
| 40–41 | 0.620 | 0.326 |
| 42–43 | 0.335 | 0.335 |
| 44–45 | 2.514 | 1.823 |
| 46–47 | 31.409 | 31.409 |
| 47–48 | 0.302 | 0.302 |
| 48–49 | 0.832 | 0.547 |
| 52–53 | 0.266 | 0.266 |
| 54–55 | 1.447 | 0.451 |
| 55–56 | 0.797 | 0.797 |

## Rule and reproduction

A ray votes for an intervening layer if its M7 peak has prominence above 50 toward both flanks. We divide the Gaussian-smoothed vote count by the smoothed active mask at σ = 6 input grid spacings. We keep the fitted vertices where at least half the local weight votes yes. After the usual distortion checks we keep only components of complete edge-connected quads reaching 0.25 cm². The test stops if the retained vertices would create an extra quad outside the mask.

```bash
c++ -O3 -std=c++17 -fPIC -shared recto/winding/distance.cpp -o recto/winding/distance.so
python3 -m recto.winding.regional_test case50.json --case 50 --fetch cache
python3 -m recto.winding.regional_test all71.json --fetch cache
```

To add VC3D use the [same build and complete M7 store](README.md) as in the one-sheet study. Generate the 12 controls once, then add `--vc native` to the test command. Keep new output paths for every run.

```bash
for i in 50 35 36 41 42 43
do
  python3 -m recto.stack.vc 139 $((i-1)) out 1 native --apprun /path/to/AppRun --fetch cache --m7 /path/to/surface.zarr
  python3 -m recto.stack.vc 139 $((i+1)) in 1 native --apprun /path/to/AppRun --fetch cache --m7 /path/to/surface.zarr
done
```
