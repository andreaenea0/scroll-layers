"""Write a local NGFF image and VC3D review points from one native raw CT cube.

The preview points mark intense responses, which may be echoes, neighbouring ink
or false detections. No point is asserted to be ink or to be on the papyrus face.
"""

import argparse
import csv
import json
import time
import uuid
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi


def highlight(s, limit=12):
    """Spatially distinct maxima after small 3D smoothing. Keep a margin at edges."""
    smooth = ndi.gaussian_filter(s, 1.35)
    u = smooth[16:-16, 16:-16, 16:-16]
    m = ndi.maximum_filter(u, 13)
    peaks = np.column_stack(np.where((u == m) & (u >= 0.5))) + 16
    if not len(peaks):
        return []
    values = smooth[tuple(peaks.T)]
    picked = []
    for i in np.argsort(-values, kind="stable"):
        p = peaks[i]
        if all(np.sum((p - q[0]) ** 2) >= 32**2 for q in picked):
            picked.append((p, float(s[tuple(p)]), float(values[i])))
            if len(picked) >= limit:
                break
    return picked


def write_points(out, peaks, start):
    marks = {}
    with (out / "peaks.csv").open("x", newline="") as f:
        rows = csv.writer(f)
        rows.writerow(["rank", "x", "y", "z", "local_x", "local_y", "local_z", "score", "smoothed"])
        for i, (p, value, mean) in enumerate(peaks, 1):
            xyz = (start + p)[::-1].tolist()
            rows.writerow([i, *xyz, *p[::-1], value, mean])
            marks[str(i)] = dict(p=xyz, creation_time=0, wind_a=None)
    if marks:
        collection = dict(
            uuid=str(uuid.uuid4()),
            name="Ink Cube candidates",
            points=marks,
            metadata=dict(winding_is_absolute=False),
            color=[1.0, 0.58, 0.08],
        )
        doc = dict(vc_pointcollections_json_version="1", collections={"1": collection})
        (out / "review.json").write_text(json.dumps(doc, indent=2) + "\n")


def ngff(path, raw, scores, start, pitch):
    """Single-scale OME-Zarr v0.4. Store CT values and full score precision."""
    import zarr
    from numcodecs import Blosc

    root = zarr.open_group(str(path), mode="w-", zarr_format=2)
    a = root.create_array(
        "0",
        shape=(2, 256, 256, 256),
        chunks=(1, 64, 64, 64),
        dtype="<f4",
        compressor=Blosc(cname="zstd", clevel=3, shuffle=Blosc.BITSHUFFLE),
    )
    a[0] = raw
    a[1] = scores
    axes = [dict(name="c", type="channel")] + [
        dict(name=k, type="space", unit="micrometer") for k in "zyx"
    ]
    transform = [
        dict(type="scale", scale=[1.0, pitch, pitch, pitch]),
        dict(type="translation", translation=[0.0, *(start * pitch).tolist()]),
    ]
    root.attrs["multiscales"] = [
        dict(
            name="Ink Cube",
            version="0.4",
            axes=axes,
            datasets=[dict(path="0", coordinateTransformations=transform)],
        )
    ]

    def channel(label, colour, cap):
        return dict(
            label=label,
            color=colour,
            active=True,
            coefficient=1.0,
            window=dict(start=0.0, min=0.0, end=cap, max=cap),
            inverted=False,
        )

    root.attrs["omero"] = dict(
        name="Ink Cube",
        version="0.4",
        channels=[channel("Raw CT", "B6C5D0", 255.0), channel("Argus v3 score", "FF832D", 1.0)],
        rdefs=dict(defaultZ=128, model="color"),
    )
    root.attrs["scroll_layers"] = dict(
        origin_zyx=start.tolist(), voxel_um=pitch, axes="czyx", channels=["raw_ct", "ink_score"]
    )


def export(out, raw, scores, start, pitch):
    if (
        raw.shape != (256,) * 3
        or raw.dtype != np.uint8
        or scores.shape != raw.shape
        or scores.dtype != np.float32
        or not np.isfinite(scores).all()
        or not (0 <= scores.min() and scores.max() <= 1)
    ):
        raise ValueError("Check CT and probability arrays")
    start = np.asarray(start)
    if (
        not np.isfinite(pitch)
        or pitch <= 0
        or start.shape != (3,)
        or start.dtype.kind not in "ui"
        or np.any(start < 0)
    ):
        raise ValueError("Check origin and isotropic voxel pitch")
    out.mkdir(parents=True)
    ngff(out / "cube.ome.zarr", raw, scores, start, pitch)
    peaks = highlight(scores)
    write_points(out, peaks, start)
    return len(peaks)


def load_volume(args):
    """Read exactly one crop, with z,y,x in voxel coordinates."""
    if args.demo_841:
        from .disk_ct import volume
        from .ink_841 import axis
        from .ink_tiles import readcube, tilt

        if not (args.fetch or args.offline) or any(
            t is not None for t in (args.origin, args.pitch, args.radial)
        ):
            raise ValueError("Use --fetch CACHE or --offline CACHE and the fixed demo coordinates")
        cache = args.fetch or args.offline
        pos = np.array([14208, 4032, 3456])
        v = volume("PHerc0841", "20250821151531", cache, bool(args.fetch))
        if args.axis_free:
            return readcube(v, pos), pos, 9.366, None
        line = axis(cache / "benchmark841", bool(args.fetch))
        return readcube(v, pos), pos, 9.366, tilt(pos, line)
    if args.fetch or args.offline:
        raise ValueError("Local inputs use local weights. Cache options are for the demo.")
    if args.pitch is None or (args.radial is None and not args.axis_free) or args.origin is None:
        raise ValueError(
            "Supply --origin Z Y X, --pitch MICRONS and either --radial DY DX or --axis-free"
        )
    pos = np.array(args.origin)
    if np.any(pos < 0) or not np.isfinite(args.pitch) or args.pitch <= 0:
        raise ValueError("Check voxel size and origin")
    if args.zarr_array:
        import zarr

        a = zarr.open_array(str(args.zarr_array), mode="r")
        if a.ndim != 3 or a.dtype != np.uint8 or np.any(pos + 256 > np.asarray(a.shape)):
            raise ValueError("Expected complete crop inside a 3D uint8 z,y,x array")
        raw = a[tuple(slice(int(k), int(k) + 256) for k in pos)]
    else:
        raw = np.load(args.cube, allow_pickle=False)
    return raw, pos, args.pitch, None if args.axis_free else np.array([0.0, *args.radial])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path, help="New output directory")
    sources = parser.add_mutually_exclusive_group(required=True)
    sources.add_argument("--cube", type=Path, help="One native 256³ uint8 .npy")
    sources.add_argument(
        "--zarr-array", type=Path, help="Local full-resolution 3D Zarr array, e.g. scan.zarr/0"
    )
    sources.add_argument(
        "--demo-841", action="store_true", help="Reconstruct the public PHerc. 841 development cube"
    )
    inputs = parser.add_mutually_exclusive_group()
    inputs.add_argument("--fetch", type=Path)
    inputs.add_argument("--offline", type=Path)
    parser.add_argument(
        "--origin", type=int, nargs=3, metavar=("Z", "Y", "X"), help="Native index of local 0,0,0"
    )
    parser.add_argument("--pitch", type=float, help="Isotropic native pitch in micrometers")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--axis-free", action="store_true", help="Infer both orientations from CT")
    mode.add_argument(
        "--radial", nargs=2, type=float, metavar=("DY", "DX"), help="Crop center minus axis center"
    )
    parser.add_argument("--weights", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=2)
    args = parser.parse_args()
    if args.out.exists() or args.threads < 1:
        parser.error("Use a new directory and at least one thread")
    from .ink_argus import reader
    from .ink_cube import InkCube

    raw, pos, pitch, radial = load_volume(args)
    read = reader(args.weights, fetch=bool(args.fetch), threads=args.threads)
    start = time.perf_counter()
    field = InkCube(raw, radial, read)
    scores = field.dense()
    sec = time.perf_counter() - start
    count = export(args.out, raw, scores, pos, pitch)
    details = dict(
        origin_zyx=pos.tolist(),
        voxel_um=pitch,
        radial_zyx=None if radial is None else radial.tolist(),
        axis_free=args.axis_free,
        review_points=count,
        reader_calls=field.calls,
        seconds=round(sec, 3),
        demo_pherc0841=args.demo_841,
    )
    (args.out / "summary.json").write_text(json.dumps(details, indent=2) + "\n")
    print(json.dumps(details))


if __name__ == "__main__":
    main()
