"""Build a sparse, native-coordinate VC3D score overlay from an Ink Cube review.

The score volume is a display layer. Zero means unmeasured, 1..255 represents
0..1. No source CT or existing annotations are ever modified.
"""

import argparse
import json
from pathlib import Path

import numpy as np
import zarr

DEMO_SHAPE = (19400, 7703, 7703)
DEMO_ORIGIN = (14208, 4032, 3456)


def view(start):
    return tuple(slice(int(i), int(i) + 256) for i in start)


def write_overlay(path, scores, start, shape):
    """Use scan indices without asking the viewer to apply any translation."""
    start = np.asarray(start)
    dims = np.asarray(shape)
    value = np.asarray(scores)
    if (
        start.shape != (3,)
        or dims.shape != (3,)
        or dims.dtype.kind not in "iu"
        or start.dtype.kind not in "iu"
    ):
        raise ValueError("Expected integer ZYX origin and full scan shape")
    if (
        np.any(start < 0)
        or np.any(dims < 256)
        or np.any(dims > 2**31 - 1)
        or np.any(start > dims - 256)
    ):
        raise ValueError("Review crop does not fit the source volume")
    if (
        value.shape != (256,) * 3
        or value.dtype.kind != "f"
        or not np.isfinite(value).all()
        or value.min() < 0
        or value.max() > 1
    ):
        raise ValueError("Expected a complete float score cube in [0,1]")
    path = Path(path)
    if path.suffix != ".zarr":
        raise ValueError("Choose a new folder ending in .zarr")
    path.mkdir(parents=True, exist_ok=False)
    root = zarr.open_group(str(path), mode="w-", zarr_format=2)
    a = root.create_array(
        "0",
        shape=tuple(int(n) for n in dims),
        chunks=(64, 64, 64),
        dtype="u1",
        fill_value=0,
        compressor=None,
        chunk_key_encoding={"name": "v2", "separator": "/"},
    )
    levels = (1 + np.rint(value.astype("f8") * 254)).astype("u1")
    a[view(start)] = levels
    info = dict(
        axes="zyx",
        origin_zyx=start.tolist(),
        extent_zyx=[256] * 3,
        scan_zyx=dims.tolist(),
        meaning="0 outside crop, (byte-1)/254 inside",
    )
    root.attrs["scroll_layers"] = info
    return info


def make(review, out, scan=None):
    """Check the stored CT against a user-supplied array before locating the overlay."""
    review = Path(review)
    rec = json.loads((review / "summary.json").read_bytes())
    cube = zarr.open_group(str(review / "cube.ome.zarr"), mode="r")
    info = cube.attrs["scroll_layers"]
    start = np.asarray(rec["origin_zyx"])
    a = cube["0"]
    if (
        info.get("axes") != "czyx"
        or info.get("channels") != ["raw_ct", "ink_score"]
        or info["origin_zyx"] != start.tolist()
        or a.shape != (2, 256, 256, 256)
    ):
        raise ValueError("Review origin or channels disagree")
    if start.shape != (3,) or start.dtype.kind not in "ui" or np.any(start < 0):
        raise ValueError("Check review origin")
    if scan is None:
        if (
            not rec.get("demo_pherc0841")
            or tuple(start) != DEMO_ORIGIN
            or rec.get("voxel_um") != 9.366
        ):
            raise ValueError("Supply the local full-resolution scan array using --scan")
        shape = DEMO_SHAPE
    else:
        source = zarr.open_array(str(scan), mode="r")
        if (
            source.ndim != 3
            or source.dtype != np.uint8
            or not np.array_equal(source[view(start)], a[0])
        ):
            raise ValueError("CT voxels in review do not match this scan and origin")
        shape = source.shape
    return write_overlay(out, a[1], start, shape)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("review", type=Path, help="Existing directory from ink_volume")
    parser.add_argument("overlay", type=Path, help="New sparse .zarr volume")
    parser.add_argument(
        "--scan",
        type=Path,
        help="Native source array, e.g. scan.zarr/0. Optional for the PHerc. 841 demo.",
    )
    args = parser.parse_args()
    print(json.dumps(make(args.review, args.overlay, args.scan)))


if __name__ == "__main__":
    main()
