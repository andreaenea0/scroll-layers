# Data, attribution and reuse

The [MIT license](LICENSE) covers the original software in this repository. No third-party model weights, raw CT volumes, complete ATLAS meshes or upstream evaluation packages are bundled. Except for the legacy sources described below, CT panels, comparison tables and other derived data in [evidence](evidence/), [validation](validation/), [regions](regions/) and [examples](examples/) are supplied under [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/), subject to the source terms below. Please keep these credits with any redistribution. Third-party projects retain their own terms.

## Native scans

Source and terms · [Vesuvius Challenge data portal](https://scrollprize.org/data#licenses) · [Open data bucket](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/)

Giorgio Angelotti, Stephen Parsons, Sean Johnson, Elian Rafael Dal Prà, Johannes Rudolph, Paul Tafforeau, Alessandro Mirone, Paul Henderson, Hendrik Schilling, Forrest McDonald, David Josey, Youssef Nader, C. Seth Parker, W. Brent Seales. *Vesuvius Challenge - CT Scans of Herculaneum Papyri*. Vesuvius Challenge.

The [evaluation manifest](https://huggingface.co/CanadaApollo6/sheet-tracer-ct-accept/blob/36262f70820155b196e5c2cd3468923011e34201/eval/starts.json) identifies the native acquisition of each evaluated start. The four seven-point comparison images use the full start IDs as filenames. The following table identifies their level-0 stores.

| Scroll | Acquisition | Native pitch |
|---|---|---:|
| PHerc0125 | [20250821151825](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0125/volumes/20250821151825-9.362um-1.2m-113keV-masked.zarr/0/.zarray) | 9.362 µm |
| PHerc0800 | [20250521135224](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0800/volumes/20250521135224-8.640um-1.2m-116keV-masked.zarr/0/.zarray) | 8.640 µm |
| PHerc1203 | [20250820131727](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc1203/volumes/20250820131727-9.362um-1.2m-113keV-masked.zarr/0/.zarray) | 9.362 µm |
| PHerc1447 | [20250521151220](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc1447/volumes/20250521151220-8.640um-1.2m-116keV-masked.zarr/0/.zarray) | 8.640 µm |

Alterations for those four figures include cropping, sampling the CT on interpolated surfaces, linear grayscale windowing to 36–178 and drawing surface intersections, hatching and labels. These are diagnostic CT views. No missing surface texture was reconstructed. Statistics, grids and timings were computed separately from the rendered images.

### Guided continuation

PHerc0211 uses [acquisition 20250821151803](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0211/volumes/20250821151803-9.362um-1.2m-113keV-masked.zarr/0/.zarray) with [public segment 20261028201525](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0211/segments/20261028201525-crop1711-lines123-v9/mesh/20261028201525-on-20250821151803-9.362um.tifxyz/meta.json) at 9.362 µm. [Source digests](edge_trial/sha256.json) identify the original pitch-20 TIFXYZ. The experiments use selected sparse guide positions on this surface as prompts, with the remaining positions retained for evaluation.

The [PHerc0211 review packet](docs/review.md) uses that acquisition and segment. It includes a derived surface, five review coordinates, grayscale CT crops, resampled surface views and the XY intersections of two fits and the published mesh. Display values are windowed to 36–178. The optional PHerc0211.vcobj stores the same derived surface and five points in the [VC object format](docs/vc3d.md) using the volume ID in the [public catalog](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/metadata.json). The CT, geometry, coordinates and derivative images are under [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). The original offline viewer code is MIT. Its build uses the same [registered case](evidence/revised/registered-0211.json) as the large guided example.

The [region manifest](regions/sources.json) identifies the native meshes and SHA-256 digests for PHerc0800, PHerc1203, PHerc0841 and PHerc0009B. [Guide coordinates](regions/first/guides.json) are subsampled numeric derivatives of these released surfaces. Their entries name the native volume. [Selection metadata](regions/first/selection.json) record the exact crops. These data are credited to the Vesuvius Challenge scan teams named above under [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). The original meshes are not bundled.

Additional Vesuvius Challenge surfaces and their CT volumes are indexed in the following manifests. The coordinates used for testing are subsets or transformations of these released data. Names shared across reconstructions need not imply identical XYZ coordinates.

| Data | Scan IDs and provenance |
|---|---|
| Second set, placement errors, real gaps | [PHerc0139, PHerc0306B, PHerc0343, PHerc0814 and PHerc1447](regions/second/registration-plan.json) with [native volume URLs](regions/second/curves.json) |
| Third set, withheld holes and rollout | [PHerc0172, PHerc0343P and PHerc0500P2](regions/third/registration.json) with [native volume URLs](regions/third/curves.json) |
| Paired VCTomo trials | [Original and paired registrations](regions/vctomo-sites.json) for PHerc0172 (20241024131839 and 20261206143101) and PHerc0306B (20250521133212 and 20261202112005) |
| Fourth set and spatial follow-up | [PHerc0172 (20241024131839), PHerc1667 (20251217075048) and PHercParis4 (20260411134726)](regions/fourth-sites.json) |

The large [surface and slice figures](docs/spans.md) use the PHerc0211 segment linked above, PHerc0139 region 2 (20250728140407) and PHerc1447 region 1 (20250521151220). The [edit example](docs/edits.md) uses the first set's PHerc0800 crop. The panels reproject measured CT into surface coordinates, use shared grayscale limits within each comparison and overlay mesh intersections, masks and markers. Proposed sites in simulated edits were moved using the public reference. See the rendering code for [guided surfaces](bench/guide_panels.py) and [edit crops](bench/edit_panels.py). No synthetic papyrus texture or predicted text was added.

### Legacy scans

The [2023 PHercParis4 study](validation/README.md) uses acquisition 20230205180739. Its [specific source terms](https://dl.ash2txt.org/LICENSE.txt) apply to the CT, labels and any crops. This repository makes no CC BY-NC grant for that material. See [the study sources](validation/SOURCES.md). The PHercParis4 spatial study in [regions](regions/fourth-sites.json) uses the separate 2026 acquisition 20260411134726.

Where legacy data are used (including the separate PHercParis4 check), data used in the preparation of this work were obtained from the EduceLab-Scrolls dataset, copyright EduceLab/The University of Kentucky.

Parsons, S., Parker, C. S., Chapman, C., Hayashida, M., & Seales, W. B. (2023). *EduceLab-Scrolls: Verifiable Recovery of Text from Herculaneum Papyri using X-ray CT*. ArXiv [Cs.CV]. [doi:10.48550/arXiv.2304.02084](https://doi.org/10.48550/arXiv.2304.02084).

## Geometry and comparisons

- [Qualzz20, ATLAS-15k](https://huggingface.co/datasets/Qualzz20/ATLAS-15k/tree/fabd0c5496d5584a5f4c5783ee60d471198e182f), MIT as indicated in the dataset card. Used for reference grids and development starter selection. The example reference views resample these meshes. The underlying CT retains its separate terms.
- [CanadaApollo6, sheet-tracer-ct-accept](https://huggingface.co/CanadaApollo6/sheet-tracer-ct-accept/tree/36262f70820155b196e5c2cd3468923011e34201/eval), CC BY-NC 4.0 as indicated on the model card. Source of the evaluation protocol, prompts, named examples and per-start scores. We recomputed aggregate metrics, added block intervals, scored our own grids and reran both alternatives with a pinned [CPU adapter](comparisons/README.md). [Published evaluation notes](https://huggingface.co/CanadaApollo6/sheet-tracer-ct-accept/blob/36262f70820155b196e5c2cd3468923011e34201/eval/README.md).
- [Vesuvius Challenge, Villa](https://github.com/ScrollPrize/villa) (MIT, copyright 2024 Vesuvius Challenge), including [CanadaApollo6's PR 3024](https://github.com/ScrollPrize/villa/pull/3024) at [d4f8ee8](https://github.com/CanadaApollo6/villa/tree/d4f8ee852f85f1561df8d042e98b4c55fb60b316). Source of the Villa and CT accept pipelines in the separate CPU comparison.
- [ScrollPrize, sheet_tracer_7pt_gap60](https://huggingface.co/scrollprize/sheet_tracer_7pt_gap60/tree/443497f0f584f6b3e414b4379c6ad4ed1d7faacc). Weights used only to rerun alternatives. Check the upstream terms separately. This project grants no license to those weights.

### Additional surface and gap tests

- The [24 spatial regions](regions/transport-data/sites.json) and [49-point inputs](regions/transport-data/marks.json) derive from registered meshes of PHerc0172, PHerc1667 and PHercParis4. The three B1 figures sample those acquisitions in their original coordinate frames. [Rendering procedure](bench/transport_panels.py).
- [Alex Thimonier, Villa PR 3008](https://github.com/ScrollPrize/villa/pull/3008) and the [pinned PHerc.9B comparison package](https://github.com/alexthimonier/villa/tree/9f296e2cf88501fadb0c1aec0a4feef74c8cb523/validation/inpaint-9b) supply window choices, masks, donor IDs, standard Inpaint outputs and competing projections. Our comparisons recompute normal errors from the public XYZ arrays. This project implements its own normal-intersection, boundary correction and acceptance procedure.
- [daskaersan, vc-inpaint-trust v0.1.0](https://github.com/daskaersan/vc-inpaint-trust/releases/tag/v0.1.0) provides the underlying donor meshes and the second collection of original, punched and Inpaint-filled geometry, including the separated PHerc1447 example. The comparison uses the numerical data only. The original software and its license remain with its authors.
- [PHerc.9B](https://scrollprize.org/data_browser/PHerc0009B), scan 20250820154339 at level 2, nominal voxel spacing 9.604 µm, supplies the [transfer comparisons and original gap figure](docs/transfer.md). The views and XY sections were computed from measured CT and registered geometry. The figures, numerical derivatives and edited coordinates are adapted from the Vesuvius Challenge data credited above under [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). The [reader](bench/overlap_inputs.py) pins both input packages by public URL and SHA-256. No upstream archive or executable is redistributed here.

### CT refitting

- The [Inpaint refit](docs/refit.md) uses the same vc-inpaint-trust v0.1.0 numerical release on PHerc.9B, PHerc0139, PHerc0800 and PHerc1447. The [four CT acquisitions](bench/refit_trial.py) and [separate PHerc0814 example](bench/refit_fifth.py) are pinned in the scripts. The images use the Vesuvius Challenge CT and meshes provided in that release. The support and trust flags are the upstream authors' original classifications.
- The [PHerc0814 example archive](https://github.com/daskaersan/vc-inpaint-trust/releases/download/v0.1.0/vc-inpaint-trust-example-PHerc0814.tar.gz) from daskaersan supplies the punched, unpunched and Inpaint meshes and support layer on segment 20250925161630. CT is from acquisition 20250804134230 at 9.362 µm per voxel. The derived measurements and panels use [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/) with the credits above. Original archives and upstream executables remain at their sources.

### Native pitch-20 controls

- The [overlap cohort](docs/paired.md) uses public TIFXYZ geometry from PHerc0500P2 (20250820143440), PHerc0814 (20250804134230) and PHerc0009B (20250521125136). [File paths, byte counts and hashes](bench/paired-inputs.json) identify the exact variants. We chose the pair list using the [ghostkit overlap audit by EconLearn](https://github.com/EconLearn/ghostkit/blob/main/audit/AUDIT.md) as a lead and measured the original pitch-20 surfaces ourselves.
- The [masked trials](bench/paired_trial.py) use the native 9.362 µm CT scans and corresponding `surface-20260413222639-surface-m7-L0-th0.2.zarr` predictions from the Vesuvius Challenge open bucket on PHerc0500P2 and PHerc0814. The comparison uses the [VC3D build at 728f25b](https://github.com/ScrollPrize/villa/tree/728f25be9a086c530cfaed82836b3da0036dc1db). The original executable and M7 volumes are obtained separately.
- The paired images adapt the CT and meshes credited above under [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). They show crops, surface sampling, linear grayscale windowing, XY intersections and labels. Scripts and hashes identify the masked positions and corrections.

All numerical comparisons and interpretations here are the responsibility of this project. The upstream authors and data providers have not endorsed the results.

## Recto extension examples

[RectoLocalScrollSolvers](https://github.com/nestorvfx/RectoLocalScrollSolvers/tree/54435f432b755469c4214105037507f667dd18f9/benchmark), Mihajlo Nestorović / nestorvfx. Public [PHerc. 211 input and reference](https://github.com/nestorvfx/RectoLocalScrollSolvers/tree/54435f432b755469c4214105037507f667dd18f9/benchmark/finetune_pherc0211) and [PHerc. 139 example](https://github.com/nestorvfx/RectoLocalScrollSolvers/tree/54435f432b755469c4214105037507f667dd18f9/examples/extension_1.9mm). See the [case data terms](https://github.com/nestorvfx/RectoLocalScrollSolvers/blob/54435f432b755469c4214105037507f667dd18f9/benchmark/finetune_pherc0211/LICENSE.md) and upstream [MIT license](https://github.com/nestorvfx/RectoLocalScrollSolvers/blob/54435f432b755469c4214105037507f667dd18f9/LICENSE). The numerical case data and derived measurements in [recto](recto/) follow [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). The original solver and example code are MIT. Our examples extend the measured bands on native CT and write new coordinate images. Original CT credits above apply. Upstream scores and the reference metric are attributed in [the comparison](recto/README.md).

## GrowPatch refit

The [small PHerc. 139 example](recto/fixtures/README.md) contains a 40 × 40 excerpt of the registered winding 58 and a 40 × 40 GrowPatch proposal on the same grid. It uses the official [mesh](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0139/segments/20260210000000-w058_2026021020/mesh/20260210000000-on-20250728140407-9.362um-t2.tifxyz/meta.json), PHerc. 139 native CT and corresponding [M7 prediction](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0139/representations/predictions/surfaces/20250728140407-surface-20260413222639-surface-m7-L0-th0.2.zarr/.zgroup) and normal grids from the Vesuvius Challenge open dataset credited above. We ran [GrowPatch](https://github.com/ScrollPrize/villa/releases/tag/vc3d-archive-latest-454931750) with the benchmark's official inputs. We exported their coordinates to CSV and resampled the CT on three surfaces for comparison. [The benchmark description](recto/refit.md) gives the sources and method for the scores. The CSV, numerical measurements and CT panels are derived data under [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/).

## VC3D edge extension

[Native grid trials and source links](recto/field.md) · [Fine-grid FoldBridge trials](recto/foldbridge.md). The meshes, raw CT and M7 volume metadata are from the Vesuvius Challenge open dataset. The [FoldBridge walk](https://github.com/ScrollPrize/villa/tree/728f25be9a086c530cfaed82836b3da0036dc1db/volume-cartographer/apps/VC3D) is part of VC3D. We use its public executable and compare the results with corrections from our own solver. Selection and scoring use [Mihajlo Nestorović’s public benchmark](https://github.com/nestorvfx/RectoLocalScrollSolvers/tree/54435f432b755469c4214105037507f667dd18f9). Numerical measurements and derived comparison materials are under [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/).

### Downstream ink comparison

[The 24-region experiment](recto/reading.md) uses [Scroll Prize's public labels and supervision masks](https://huggingface.co/buckets/scrollprize/datasets/resolve/ink_9um/README.md) and five [public meshes and surface volumes](recto/reading-plan.json) on PHerc. 139 under the Vesuvius Challenge data terms. Reader V4 is by [DomRusso2](https://github.com/DomRusso2/reader-v4). Its [released weights](https://huggingface.co/domenicor046/reader-v4) are MIT-licensed. We used the [Villa model and VC3D renderer](https://github.com/ScrollPrize/villa/tree/728f25be9a086c530cfaed82836b3da0036dc1db). Only aggregate and per-region numerical comparisons are included. No model weights, ink maps, labels or readings are distributed.

### Browser package

The [local browser application](recto/desk/README.md) includes the same [winding 58 data](recto/fixtures/README.md) credited above, four derived CT panels and a numerical check of the recalibrated coordinates. The embedded example data and panels retain [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). The original application code is [MIT](LICENSE).

### Anchored profile flow

The [recovery example](recto/flow/development.md) uses the Vesuvius Challenge [PHerc. 139 open scan](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0139/volumes/20250728140407-9.362um-1.2m-113keV-masked.zarr/.zattrs), its [M7 prediction](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0139/representations/predictions/surfaces/20250728140407-surface-20260413222639-surface-m7-L0-th0.2.zarr/.zattrs) and the [five public meshes](recto/reading-plan.json). The [winding 35 fixture](recto/flow/w035.npz) stores 4,800 coordinates resampled from the published mesh and 14,400 generated by [GrowPatch via the upstream benchmark](https://github.com/nestorvfx/RectoLocalScrollSolvers/tree/54435f432b755469c4214105037507f667dd18f9) at region 1. The CT panels are re-rendered from the open scan with mesh intersections added on the XY slices. The panels, fixture and numerical results retain [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). The original solver code is [MIT](LICENSE). Reader and labeling credits are listed above.

## Intervening windings

The [winding reconstruction](recto/winding/README.md) uses PHerc. 139 from the Vesuvius Challenge open bucket, with the full CT credits above. The [manifest](recto/winding/inputs.json) identifies the registered T2 coordinates, scan and public M7 prediction. The duplication count compares the public [w045 original](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0139/segments/20260126000000-w045_2026012619/mesh/intermediate/tifxyz_original/meta.json) and [w046 original](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0139/segments/20260325000000-w046_20260325/mesh/intermediate/tifxyz_original/meta.json) using [nerln's alignment](https://github.com/ScrollPrize/villa/issues/1547). The control software is [VC3D](https://github.com/ScrollPrize/villa/tree/728f25be9a086c530cfaed82836b3da0036dc1db). The [independent comparison](recto/winding/results.md) uses [7jycwjmbfn-eng's PHerc. 139 physical audit](https://github.com/7jycwjmbfn-eng/pherc0139-physical-audit) and its [v1.0 labels](https://github.com/7jycwjmbfn-eng/pherc0139-physical-audit/releases/tag/v1.0) from a second acquisition. The review and supported archives contain meshes derived from the two surrounding surfaces and M7 through normal sampling, depth selection and geometric filtering. The [panels](recto/winding/panels.md) sample the open full-scroll scan on the three meshes and overlay triangle intersections on native CT sections. All derived coordinates, images and results retain [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). The original solver and measurement code are [MIT](LICENSE).

## Ordered surface reconstruction

The [multi-sheet tool](recto/stack/README.md) uses the same PHerc. 139 data plus the Vesuvius Challenge PHerc. 1447 volume and meshes, with CT authors credited above. The [PHerc. 1447 manifest](recto/stack/1447.json) identifies the registered coordinates, voxel scale, M7 input and native scan. We use both sides to compute profiles, sum over ordered layer assignments, and export resampled TIFXYZ surfaces. Original code is [MIT](LICENSE). Derived meshes, measurements and CT views retain [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). [Windcon](https://github.com/praysimanjuntak/windcon) and [Ghostkit](https://github.com/EconLearn/ghostkit) provide prior count and geometric evidence on these intervals.
