"""Extract a review surface and optional raw CT layers from one PHerc. 139 point."""

import argparse
import json
from pathlib import Path

import numpy as np

from recto.stack.input import Scan

from .anchor import layers
from .chart_reader import xy_frame
from .data import read_xyz, sha
from .front import build, component, fit, smooth
from .polar import Polar, quads
from .polar import build as build_polar
from .restore import inputs
from .solver import incident
from .sweep import CENTER
from .unroll import area_cosine, export


def local(v, point):
    center = np.asarray(CENTER)
    radius = np.linalg.norm(point[:2] - center)
    if (
        point.shape != (3,)
        or not np.isfinite(point).all()
        or radius < 245
        or np.any(point < 0)
        or np.any(point >= v.shape[::-1])
    ):
        raise ValueError("Check seed XYZ and distance from axis")
    width = int(np.ceil(211 * 4096 / (2 * np.pi * radius))) + 8
    alpha = int(np.rint(np.arctan2(*(point[:2] - center)[::-1]) * 4096 / (2 * np.pi)))
    first = alpha - width
    mid = int(np.rint(radius))
    delta = min(480, mid - 220)
    z0 = int(np.rint(point[2] * 0.5)) * 2 - 216
    survey = Polar(center, mid, delta, 2 * width + 1, start=first, period=4096)
    raw = []
    for z in range(z0 // 192 * 192, z0 + 434, 192):
        low = max(0, (z0 - z) // 2)
        high = min(96, (z0 + 434 - z) // 2)
        if high > low:
            raw.append(survey.material(v, z, part=slice(low, high))[0])
    x = np.concatenate(raw, axis=0)
    assert x.shape == (217, 2 * width + 1, 2 * delta + 1)
    return x, dict(z0=z0, start=first, r0=mid - delta, point=point.tolist(), shape=list(x.shape))


def retain(r, valid, xtol=5, ztol=3):
    ok = valid.copy()
    for a, b, u, v, t in [
        (r[:-1], r[1:], ok[:-1], ok[1:], ztol),
        (r[:, :-1], r[:, 1:], ok[:, :-1], ok[:, 1:], xtol),
    ]:
        bad = (abs(a - b) > t) & u & v
        u[bad] = False
        v[bad] = False
    ok &= ~incident((area_cosine(2 * r)[1] < 0.1) & quads(ok))

    valid = component(ok, 10)
    return np.where(valid, r, -1)


def trace(m, info):
    point = np.array(info["point"])
    radius = np.linalg.norm(point[:2] - CENTER)
    arc = radius * 2 * np.pi / 4096
    raw, ok, _ = fit(m, radius - info["r0"], arc)
    if not ok.any():
        return None
    h = np.where(ok > 0, raw + info["r0"], -1)
    corrected = retain(smooth(h, ok > 0, arc), ok > 0)
    if not (corrected > 0).any():
        return None
    chart = (corrected * 2, info["z0"], info["start"], np.asarray(CENTER))
    return chart, np.where(corrected > 0, ok, 0)


def propose(v, point):
    field, info = local(v, point)
    return trace(field, info)


def compile_local():
    build_polar()
    build()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path, help="New output directory")
    parser.add_argument("--xyz", nargs=3, type=float, metavar=("X", "Y", "Z"), required=True)

    parser.add_argument("--layers", action="store_true", help="Sample 17 planes of raw CT")
    parser.add_argument("--build", action="store_true")
    inputs(parser)
    args = parser.parse_args()
    if args.out.exists():
        parser.error("Use a new output directory")
    if args.build:
        compile_local()
    point = np.asarray(args.xyz)
    v = Scan(139, args.fetch or args.offline, online=args.fetch is not None, m7=args.m7)
    result = propose(v, point)
    if result is None:
        parser.error("No connected patch near this seed")
    chart, support = result
    meta = dict(
        valid=int((support > 0).sum()),
        matched_before_smoothing=int((support == 1).sum()),
        cells=int(quads(support > 0).sum()),
    )
    p, n, ok = xy_frame(chart, point, support.shape[1] // 2)
    if not ok.any():
        parser.error("No supported sample positions for this seed")
    if args.layers:
        u, d = p, n
        stack = layers(v, u, d, ok)
    args.out.mkdir(parents=True)
    np.save(args.out / "support.npy", support, allow_pickle=False)
    dest = args.out / "review.tifxyz"
    digest = export(dest, *chart)
    if sha(read_xyz(dest)) != digest:
        raise ValueError("Check output grid")
    meta.update(
        point=point.tolist(),
        sha256=digest,
        valid_pixels=int(ok.sum()),
        z0=chart[1],
        start=chart[2],
        shape=list(chart[0].shape),
    )
    if args.layers:
        np.save(args.out / "layers.npy", stack, allow_pickle=False)
        np.save(args.out / "valid.npy", ok, allow_pickle=False)
        np.savez_compressed(
            args.out / "sampling.npz",
            positions=np.where(ok[..., None], u, -1),
            normals=np.where(ok[..., None], d, 0),
        )
    report = json.dumps(meta, indent=2, allow_nan=False)
    (args.out / "result.json").write_text(report + "\n", encoding="utf-8")
    print(report)


if __name__ == "__main__":
    main()
