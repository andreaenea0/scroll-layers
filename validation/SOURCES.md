# Sources, alterations and reuse

## Software

The repository's [MIT license](../LICENSE) covers the original software
in this directory. The evaluation uses the repository's own
[geometric scorer](../bench/metric.py) following the
[published seven-point protocol](https://huggingface.co/CanadaApollo6/sheet-tracer-ct-accept/blob/36262f70820155b196e5c2cd3468923011e34201/eval/README.md).
No third-party source code, models, scan blocks, masks or meshes are bundled.

## Data and derived results

Statistical derivatives for the two newer scans are provided under
[CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/), subject to
the [Vesuvius Challenge source terms and attribution requirements](https://scrollprize.org/data#licenses).
Retain these credits and describe any further changes. See also the
[repository data notice](../DATA_SOURCES.md).

**PHercParis4.** Data used in the preparation of this work were obtained
from the EduceLab-Scrolls dataset, copyright EduceLab/The University of Kentucky.

Parsons, S., Parker, C. S., Chapman, C., Hayashida, M., & Seales, W. B.
(2023). *EduceLab-Scrolls: Verifiable Recovery of Text from Herculaneum
Papyri using X-ray CT*. ArXiv [Cs.CV].
[DOI 10.48550/arXiv.2304.02084](https://doi.org/10.48550/arXiv.2304.02084).

- [Scroll 1, acquisition 20230205180739](https://dl.ash2txt.org/full-scrolls/Scroll1/PHercParis4.volpkg/volumes/20230205180739/meta.json) · [54 keV, 7.91 µm, level 0](https://dl.ash2txt.org/full-scrolls/Scroll1/PHercParis4.volpkg/volumes_zarr_standardized/54keV_7.91um_Scroll1A.zarr/0/.zarray)
- Vesuvius Challenge [manual instance labels and harmonization notes](https://dl.ash2txt.org/full-scrolls/Scroll1/PHercParis4.volpkg/volumetric-instance-labels/README.txt) · [First cube](https://dl.ash2txt.org/full-scrolls/Scroll1/PHercParis4.volpkg/volumetric-instance-labels/instance-labels-harmonized/01744_02000_04048/01744_02000_04048_mask.nrrd) · [Second cube](https://dl.ash2txt.org/full-scrolls/Scroll1/PHercParis4.volpkg/volumetric-instance-labels/instance-labels-harmonized/01744_02000_04304/01744_02000_04304_mask.nrrd)

The [2023 acquisition](https://scrollprize.org/data_browser/PHercParis4)
is part of the legacy EduceLab-Scrolls dataset. Its [source terms](https://dl.ash2txt.org/LICENSE.txt)
govern access, use and redistribution. We make no CC BY-NC grant for this
scan, its labels or crops. The optional local panel command is intended
for authorized inspection only. The reported counts include a post hoc
comparison of the selected intersections on Z 1924–1928.

**PHerc0841 and PHerc0009B.** Giorgio Angelotti, Stephen Parsons, Sean
Johnson, Elian Rafael Dal Prà, Johannes Rudolph, Paul Tafforeau, Alessandro
Mirone, Paul Henderson, Hendrik Schilling, Forrest McDonald, David Josey,
Youssef Nader, C. Seth Parker, W. Brent Seales. *Vesuvius Challenge - CT Scans
of Herculaneum Papyri*. Vesuvius Challenge.

| Scroll | CT acquisition | TIFXYZ segment | Source notes |
|---|---|---|---|
| PHerc0841 | [20250821151531, 9.366 µm](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0841/volumes/20250821151531-9.366um-1.2m-113keV-masked.zarr/0/.zarray) | [20260220213127-w00](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0841/segments/20260220213127-w00/mesh/20260220213127-on-20250821151531-9.366um.tifxyz/meta.json) | [Resumed GrowPatch](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0841/segments/20260220213127-w00/mesh/intermediate/tifxyz_original/meta.json) |
| PHerc0009B | [20250521125136, 8.640 µm](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0009B/volumes/20250521125136-8.640um-1.2m-116keV-masked.zarr/0/.zarray) | [20250510172639](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0009B/segments/20250510172639/mesh/20250510172639-on-20250521125136-8.64um.tifxyz/meta.json) | [Operator unspecified](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0009B/segments/20250510172639/mesh/intermediate/tifxyz_original/meta.json) |

The evaluation subdivides published bilinear surfaces in memory, without
shifting or smoothing them. The measurements and conclusions are those
of this project. The upstream data providers have not endorsed the results.
