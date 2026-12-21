# Repair an enclosed hole in VC3D

This command proposes new vertices in a **separate TIFXYZ**, marks the exact changes and writes one review point per proposed gap. It reads a pitch-20 mesh and the M7 prediction for the same scan. It runs on a CPU. The example uses a real PHerc. 814 surface with five missing regions.

## Run the example

From the repository root, use a Python 3.10+ environment with the following dependencies. The command needs no locally built C++ extension. Allow about 26 MB for the mesh and M7 blocks in the example cache, in addition to the Python packages.

```sh
python -m pip install numpy scipy tifffile imagecodecs numcodecs
python -m recto.flow.mend example review-814 --fetch ../cache
```

The example keeps all **40,621** measured vertices, proposes **145** new ones in three gaps and defers the other two because their grid geometry is distorted. We verified all coordinates and the three marker locations after writing and reloading the files. Use `--offline ../cache` and a new output directory to repeat it without a network connection.

1. In the native PHerc. 814 acquisition `20250804134230`, open `review-814/candidate.tifxyz` as a separate surface. Keep the original open for comparison.
2. Load `review-814/check.vcobj` as a point collection. The first point is the largest departure from plain interpolation. Check that the surface follows the same sheet on both sides of that point. Look at several neighboring transverse cuts before accepting anything.
3. `review-814/inferred.tif` is white exactly at the new vertices. `review.json` lists each interior gap, its bounds in zero-based row and column coordinates, its status and the maximum displacement where measured. Use the displacement to prioritize review. It does not estimate accuracy.

The [original mesh](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0814/segments/20250929040153-auto_grown_20250929040153260/mesh/20250929040153-on-20250804134230-9.362um.tifxyz/meta.json) stays in the cache under `PHerc0814/segments/20250929040153-auto_grown_20250929040153260/mesh/20250929040153-on-20250804134230-9.362um.tifxyz`. These real missing positions have no known answers. No output is submitted automatically.

## Use your own chart

```sh
python -m recto.flow.mend input.tifxyz proposed --scan PHerc0814-20250804134230 --fetch ../cache
```

- Replace the scroll and date with the **actual coordinate frame of your mesh**. Matching scale alone cannot establish that the frames coincide.
- To use a complete local native M7 Zarr, replace `--fetch ../cache` with `--m7 /path/to/m7.zarr`. The directory must contain `0/.zarray`. With a local volume the program treats absent chunks as zero, so a partially downloaded Zarr can give misleading results.
- To recheck a single region on the same input, add `--only 4` using the ID in `review.json`. Use a new destination each time.
- The program writes XYZ, a validity mask and new mesh metadata. It leaves source files alone and does not transfer unrelated channels. If every gap is deferred, only the report is written. Explicitly masked measured vertices and erased vertices marked in `growth_exclusions.tif` remain excluded. If any excluded cell touches the interior of a connected gap, the entire gap is deferred. Masks and markers are checked separately. A new candidate preserves exclusion markers for later repairs, including when a masked coordinate has been replaced by −1. Keep the original file if you need to restore hidden coordinates.

## How it works

The [solver](../scroll_layers/profile_match.py) aligns neighboring normal profiles, then integrates their shifts across the hole with the supplied rim fixed. The [command](../recto/flow/mend.py) considers eight-connected interior gaps. It requires two or three complete surrounding rows and columns. It checks the existing grid and its proposed fill, skips out-of-bounds or completely empty profiles, and rejects a whole gap if an incident edge falls outside 10–30 voxels or a tested triangle collapses or reverses within a quad. A cross-product magnitude below 40 square voxels counts as collapse. The two triangles use the top-left to bottom-right diagonal. These are geometric screens. Nearby sheets can still attract the result.

## Real missing regions

On 15 original PHerc. 814 files with 348 interior components, **212 regions** passed the screens, adding **22,291 of 56,297** missing vertices. All 1,366,557 measured vertices were preserved. The program left 75 components open for insufficient context and 61 for geometric distortion. With identical context and geometry checks, the simpler biharmonic control would keep 22,536 vertices. Coverage alone gives no accuracy measurement. The [separate concealed-coordinate tests](profile-results.md) compare geometry where references exist.

[Per-file counts and hashes](../evidence/mend.csv) · [Source credits and terms](../DATA_SOURCES.md) · [Inspection and mask tests](../tests/test_profile_match.py)

```sh
python -m bench.mend ../cache --fetch
python -m unittest discover -s tests -p test_profile_match.py
```
