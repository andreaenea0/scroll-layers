# Sheet identity and agreement with native TIFXYZ

Two secondary studies test the same CT solver at limit 17.5. We use a
source-specific observation mask for the standardized PHercParis4 scan.
The two masked native volumes use the default missing-data rules.
**One region of PHercParis4 has manual sheet IDs. Two other scrolls have
published surfaces.** The first study asks which sheet a continuation
intersects. The second asks how closely it follows a particular surface.
These outcomes have different denominators. Neither enters the primary
439-start table.

[Frozen study plan](../evidence/plan.json) · [Manual scores](paris.json) ·
[Mesh scores](native.json) · [Registration checks](registration.json) ·
[Data sources and licenses](SOURCES.md)

## Manual sheet identity

The CT trace reached the initial ID at **349 of 504 stations**. Straight
extrusion reached it at 41. The six starts lie on neighboring sheets
within one annotated region. Start 02, ID 162, produced no valid face pair
in the scoring band. All 84 stations from that start remain in the denominator.

| Method | Target | Other ID | Background | Outside | Short | Missing | Target / 504 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Straight extrusion | 41 | 91 | 372 | 0 | 0 | 0 | 8.13% |
| Scroll Layers | 349 | 0 | 39 | 6 | 0 | 110 | 69.25% |
| Every second column | 336 | 0 | 54 | 6 | 0 | 108 | 66.67% |
| Every second column, original validity rule | 334 | 0 | 54 | 6 | 0 | 110 | 66.27% |

The trace placed 76 of the 91 stations where extrusion hit another ID
on the initial sheet. It retained 32 of the control's 41 correct hits.
None of the trace's 388 in-bounds samples carried another ID. Background
may reflect air, omitted material or a boundary error. The 110 missing
stations, six outside the labeled cubes and gaps between samples limit
what this check can establish about sheet changes. The labels identify
the sheet body and give no measure of recto accuracy.

![Selected PHercParis4 example. Each column shows the same XY section before and after adding the manual contours.](xy.png)

*Selected after scoring.* Both paths intersect bright material. The trace
intersects target ID 163 and the control intersects ID 244 on each of five
consecutive XY planes. We selected the first stable pair in start, depth
and lateral order with the full crop and both segments crossing the same
five planes. These planes center on the control at Z 1926. The trace's
nominal scoring point is at Z 1919. The illustration has no effect on
any score. [EduceLab-Scrolls and Vesuvius Challenge credits](SOURCES.md).

As a separate post hoc check, we intersected each segment with the five
integer Z planes around its own rounded midpoint. We required all five
intersections to lie within the segment and labeled volume. Of the 349
target hits, 348 allowed this check and 313 retained the target ID on
all five planes. For extrusion, 76 of the 91 other-ID stations retained
the same other ID on all five planes.

The standardized scan contains real zero intensities. Treating every
zero as missing eliminated **all 504** scored stations. The revised
adapter takes observation support from 71 verified compressed blocks
and tests local signal separately. This restored the original six-start
result exactly. This repair was made after inspecting these controls.
Use `trace_observed` only with independent observation data.
[Details](METHODS.md#observation-support) · [Failure counts](zero-as-fill.json)

## Native surface agreement

Mean coverage rose from **24.28% to 33.72%** across the two scrolls.
Results varied substantially. The trace gained coverage on 13 starts,
lost coverage on ten and tied on one. On PHerc0009B, six starts lost
coverage despite the increase in that scroll's mean.

| Scroll | Method | Coverage | Reverse precision | Active / 12 | Distant / central faces |
|---|---|---:|---:|---:|---:|
| PHerc0841 | Straight extrusion | 18.08% | 16.96% | 12 | 661 / 993 |
| PHerc0841 | Scroll Layers | 31.06% | 56.25% | 11 | 100 / 835 |
| PHerc0841 | Every second column | 29.99% | 62.06% | 11 | 48 / 389 |
| PHerc0009B | Straight extrusion | 30.48% | 30.56% | 12 | 485 / 1,008 |
| PHerc0009B | Scroll Layers | 36.37% | 47.75% | 10 | 301 / 1,340 |
| PHerc0009B | Every second column | 35.84% | 47.74% | 10 | 137 / 648 |

On the 21 starts with central faces from both methods, reverse precision
averaged 52.00% for the trace and 25.98% for extrusion, weighting scrolls
equally. Of 2,175 central trace faces, **401 (18.44%)** were at least eight
voxels from the mesh. No folded trace faces were detected. These distances
can reflect incorrect tracing, differences between physical surfaces
or errors in the published geometry. The straight control also had higher
early coverage at 24–72 voxels (65.46% versus 45.01%). Both scrolls occur
in the separate extra ATLAS study. Windows on one scroll are correlated.

The [earlier implementation](native-original.json) covered 36.29% with
474 distant predictions among 2,436 central faces. The stricter CT
support rule trades some of that coverage for fewer distant predictions.
The native comparisons are checks on difficult local geometry. They do
not establish which physical sheet a deviation belongs to.

## Reproduce from the checkout

Use a fresh Python 3.12 environment with a C++17 compiler and Python
development headers. The [pinned packages](requirements.txt) reproduce the
prompt hashes, evaluation and tests on Linux x86-64, CPython 3.12.14.
The panel also uses DejaVu Sans regular and bold. Run from the repository
root. Set the work path to an empty local directory outside the checkout.

```bash
python -m pip install -e . -r validation/requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest validation.test_validation -v
work="$(mktemp -d)"
for study in paris native; do
    python -m validation prepare "$study" --work "$work" --fetch
    python -m validation predict "$study" --work "$work" --fetch
    python -m validation score "$study" --work "$work" --verify
done
python -m validation panel paris --work "$work"
python -m validation registration paris --work "$work" --fetch
python -m validation registration native --work "$work" --fetch
```

Paris uses 71 compressed CT chunks (about 51 MiB). The native study uses
897 uncompressed chunks (1,794 MiB). Allow about 2 GiB of local storage.
Only `--fetch` permits downloads. A complete cache can be used offline.
Each study writes its own prompts, predictions and `scores.json` below the
work path. The optional last three commands reproduce the panel and small
alignment checks. A completed prediction run is protected from overwrite.

Preparation reconstructs prompts from public sources and checks both
SHA-256 digests against the plan. Prediction reads the prompt file and CT
alone. Scoring first checks the complete prediction index, archive digests
and seven seed vertices, then reconstructs the references. The `--verify`
flag checks every reported field with absolute float tolerance 1e-12.
Library or compiler differences can cause small numerical changes. Inspect
the first discrepancy in the generated scores before interpreting it.

[Sampling, metrics and checks](METHODS.md) · [Attribution and reuse](SOURCES.md)
