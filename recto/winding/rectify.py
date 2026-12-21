"""Rectify a complete TIFXYZ. Optionally sample 17 measured CT layers in Reader V4 order."""

import argparse
import json
from pathlib import Path

import numpy as np

from . import paper, relax
from .data import read_xyz, sample, save, sha
from .disk_ct import volume


def rectify(p, scale, pitch=1.0, steps=8, flip=False, refine=12):
    """UV and the original triangle positions at regular intervals on the page."""
    if np.shape(scale) != (2,) or not np.isfinite(scale).all() or np.min(scale) <= 0:
        raise ValueError("Check input scale")
    n = paper.normals(p)
    if flip:
        n = -n
    calibrated = paper.affine(p)
    if refine < 0:
        raise ValueError("Check number of refinement steps")
    initial, count = paper.face_fit(p, calibrated, steps)
    uv, energy = relax.relax(p, initial, refine)
    h, w = p.shape[:2]
    base = np.stack(np.indices((h, w), dtype=float)[::-1], axis=2) / scale
    xyz, normal, valid, err = paper.sample_map(p, n, uv, pitch)
    report = dict(
        source_sha256=sha(p),
        source_shape=[h, w],
        triangles=2 * (h - 1) * (w - 1),
        steps=count,
        refine=len(energy) - 1,
        pitch=float(pitch),
        flip=flip,
        nominal=paper.strain(p, base),
        affine=paper.strain(p, calibrated),
        fit=paper.strain(p, uv),
        max_round_trip_error=err,
        output_shape=list(valid.shape),
        valid=int(valid.sum()),
    )
    return uv, xyz, normal, valid, report


def read_layers(v, positions, normals, valid):
    """Positions are on the input triangles. Normals are interpolated smoothed directions."""
    d = -(np.arange(-8, 9, dtype=float) + 0.5)
    result = np.zeros((17, *valid.shape), dtype=np.uint8)
    for i in range(0, len(valid), max(1, 64000 // valid.shape[1])):
        region = slice(i, i + max(1, 64000 // valid.shape[1]))
        mask = valid[region]
        if not mask.any():
            continue
        pos = positions[region][mask]
        n = normals[region][mask]
        data = sample(v, "raw", pos[:, None] + n[:, None] * d[None, :, None])
        result[:, region][:, mask] = np.rint(data).astype("u1").T
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "source", type=Path, help="Complete source TIFXYZ, with positions in isotropic voxels"
    )
    parser.add_argument("out", type=Path, help="New output directory")
    parser.add_argument("--pitch", type=float, default=1.0, help="Voxel lengths per output pixel")
    parser.add_argument("--steps", type=int, default=8)
    parser.add_argument("--refine", type=int, default=12)
    parser.add_argument("--build", action="store_true")
    parser.add_argument("--flip", action="store_true", help="Reverse the sampling normal")
    parser.add_argument("--layers", metavar="SCROLL", help="Also sample raw CT, e.g. PHerc0139")
    data = parser.add_mutually_exclusive_group()
    data.add_argument("--fetch", type=Path)
    data.add_argument("--offline", type=Path)
    args = parser.parse_args()
    if args.out.exists() or bool(args.layers) != bool(args.fetch or args.offline):
        parser.error("Choose a new directory and use --layers together with --fetch or --offline")
    if args.build:
        paper.build()
    meta = json.loads((args.source / "meta.json").read_text())
    p = read_xyz(args.source)
    uv, xyz, n, valid, report = rectify(
        p, np.asarray(meta["scale"], dtype=float), args.pitch, args.steps, args.flip, args.refine
    )
    acquisition = str(meta["volume"])
    layers = None
    if args.layers:
        v = volume(args.layers, acquisition, args.fetch or args.offline, args.fetch is not None)
        layers = read_layers(v, xyz, n, valid)
        report.update(
            raw=v.keys["raw"],
            depths=(-(np.arange(-8, 9) + 0.5)).tolist(),
            fully_nonzero=int((layers.min(0) > 0).sum()),
        )
    args.out.mkdir(parents=True)
    np.save(args.out / "uv.npy", uv / args.pitch, allow_pickle=False)
    np.save(args.out / "valid.npy", valid, allow_pickle=False)
    np.save(args.out / "normals.npy", n, allow_pickle=False)
    if layers is not None:
        np.save(args.out / "layers.npy", layers, allow_pickle=False)
    out = args.out / "review.tifxyz"
    digest = save(out, xyz, [1.0 / args.pitch] * 2, volume=acquisition)
    if digest != sha(read_xyz(out)):
        raise ValueError("Check exported coordinates")
    report.update(output_sha256=digest, volume=acquisition)
    (args.out / "report.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print(json.dumps(report, allow_nan=False))


if __name__ == "__main__":
    main()
