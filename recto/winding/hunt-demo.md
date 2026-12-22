# From a public CT crop to three editable surfaces

Start at the repository root in an isolated Python 3.12 environment on Linux. An x86 CPU with native bfloat16 support is much faster. You need no input surface, axis, marked point or label.

## Install

```sh
python3 -m pip install torch==2.10.0 torchvision==0.25.0 --index-url https://download.pytorch.org/whl/cpu
python3 -m pip install -r recto/winding/ink-requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
```

Check the [credits and licenses](../../DATA_SOURCES.md) for the Vesuvius Challenge research data, [Villa](https://github.com/ScrollPrize/villa/tree/728f25be9a086c530cfaed82836b3da0036dc1db) and [Argus v3](https://huggingface.co/ruiconte/argus-v3). Use a dedicated cache and a new output directory. With `--fetch` the script downloads 38 pinned inference files from Villa, the model (about 273 MB) and the CT blocks for one crop. For VC3D it also fetches the matching C++ headers. It checks SHA-256 digests before use.

### CPUs without fast bfloat16

If a CPU lacks fast bfloat16 operations, add `--fp32`. It keeps the same checkpoint and uses float32 in Argus v3 in place of autocast. The original bfloat16 path remains the default. Keep the same setting throughout a run. Floating-point differences can change close scores, ties and the order of proposals. Record the setting when comparing results. Use separate output folders. The depth, first-surface and regional caches already separate the two paths.

```sh
python3 -m recto.winding.hunt_demo trial-f32 --cache cache --fetch --fp32
```

This switch is also available on `ink_cube`, `ink_hunt`, `ink_region`, `ink_panels`, `ink_depth` and `ink_first`. Reader V4 in the [optional reread](ink-first.md) already uses float32.

## Run one of these

**Files only** works without VC3D.

```sh
python3 -m recto.winding.hunt_demo trial --cache cache --fetch
```

**Edit in VC3D** also needs a C++20 compiler and [the verified extracted Linux AppRun](ink-store.md#build-once) from VC3D f7756c7. Set `app` as shown there. Skip the separate `ink_store` build command. The demo builds its own copy.

```sh
python3 -m recto.winding.hunt_demo trial --cache cache --fetch --appimage "$app"
```

For a headless installation add `--offscreen` to prepare, check and close the new VC3D project. Reusing an already populated cache lets you omit `--fetch`. Use a fresh output name each time.

## What to inspect

1. **Look at the raw CT first.** In the new VC3D project the overlay is magenta. All three plane views show intersections with the first surface. Follow the line in XY to check whether it stays on the sheet. Toggle the overlay and move to the other two proposals. Nearby layers can receive similar scores. Some proposals are wrong.
2. **Choose the right coordinate frame.** The three `rank-*.tifxyz` folders contain native XYZ coordinates for the PHerc. 841 scan. The optional `project/ink-cube.vcproj` has local coordinates 0–255 and editable copies in `project/surfaces.vcobj`. Its `coordinates.json` holds the offset. The independent `review/cube.ome.zarr` contains both CT and ink channels.
3. **Keep a correction.** After saving and closing the project, [return any one surface](ink-store.md#return-a-saved-edit-to-the-original-scan) to a local copy of the full 20250821151531 scan. Use `trial/project` and the writer `trial/store/ink-store`. The demo cache alone is not a full scan.

## Reproduction check

[Source](hunt_demo.py) · [Ink field](ink-cube.md) · [How surfaces are selected](ink-hunt.md) · [Use your own scans](ink-hunt.md#local-use)

The native ZYX origin is (14208, 4032, 3456) at 9.366 µm. The raw 256³ crop has SHA-256 `7616da5964dddff2b255e97e269e3062c253f58dbbd8bd5fd421525d90b00845`. We tested the CLI with cached, checksummed inputs, a single CPU reader thread and the offscreen Linux VC3D build. The first stage took 195 seconds. Including compilation and the project check took 205 seconds. Model download and Python installation are excluded.

The test produced **19,952 / 20,507 / 14,787** complete quads and 12 suggested points. VC3D reported three surfaces, an active surface, and three intersection views. These checks cover the actual executable. They do not measure human editing time or certify sheet identity. Platform and floating-point differences can alter the ranking.

This is a development crop. See the [transfer test on 55 selected crops](ink-hunt-results.md), [loss on 12 CubeInk contexts](ink-hunt-139-results.md) and [three-scroll ink comparison](ink-panels-results.md).
