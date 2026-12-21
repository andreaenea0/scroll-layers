# SPDX-License-Identifier: MIT
"""Offline paired test of Ink Trace and Zeel Patel's One Point (MIT).

Run from the study root with an already available, trusted One Point checkout
and authorized TIFF pairs arranged as CACHE/{images,labels}/sample_*.tif.
The benchmark code is imported only for an explicitly requested local run.
No downloads, training, model weights, output files or rendered material.

    python -B -m recto.winding.one_point_eval --self-check
    python -B -m recto.winding.one_point_eval OP_ROOT CACHE --set first

The default uses the same 145-cubed scan context, extending boundary values
for the fixed 256-cubed Ink Trace input. The native context option sees more
CT and must be reported separately. The bounded context instead runs Point Patch
on the same 145-cubed region. All variants evaluate the same bounded rays.
"""
import argparse
import hashlib
from importlib.metadata import PackageNotFoundError, version
import importlib.util
import json
from pathlib import Path
import sys

import numpy as np
from scipy.spatial import cKDTree


REVISION = "ba6eef2164b5d771637525a1cb017091282730b9"
# Public Git blob IDs at https://github.com/Kapersky1337/one-point/tree/<revision>
BLOBS = {
    "bench.py": "55495c7c13240c6c691cf7da98949fa96e87f28b",
    "tracker.py": "0c1adef86259e53b46cf9d1dd723cf65124c998a",
    "cubes.json": "1d7833b16ff37d6c0b7b5fa3579073af1b9d05c7",
    "more.json": "323c24a940a0501ec3d3f55b5392158efe5afcef",
}
METHODS = ["tangent", "independent", "joint", "ink_trace"]
# Expected reproductions from the public checks. Each group gives the
# matched denominator followed by the three within-two counts.
EXPECTED = {
    "first": (32, 28, [26661, 8930, 12194, 12834], [11778, 2653, 3763, 4427]),
    "second": (31, 27, [30430, 10209, 14227, 13975], [13697, 3166, 4621, 4961]),
}


def load_reference(root):
    for name, blob in BLOBS.items():
        src = (root / name).read_bytes()
        header = f"blob {len(src)}\0".encode()
        if hashlib.sha1(header + src).hexdigest() != blob:
            raise ValueError(f"{name} must match {REVISION} byte for byte")
    manifests = {
        k: json.loads((root / name).read_bytes())
        for k, name in (("first", "cubes.json"), ("second", "more.json"))
    }
    ids = [row["images"] for group in manifests.values() for row in group.values()]
    if len(set(ids)) != len(ids):
        raise ValueError("Duplicate image between or within lists")

    def module(name):
        spec = importlib.util.spec_from_file_location(name, root / (name + ".py"))
        obj = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(obj)
        return obj

    old = sys.modules.get("tracker")
    sys.modules["tracker"] = module("tracker")
    try:
        return module("bench"), manifests
    finally:
        if old is None:
            del sys.modules["tracker"]
        else:
            sys.modules["tracker"] = old


def read_pair(cache, name, pins):
    import tifffile

    for folder in ("images", "labels"):
        path = cache / folder / name
        with path.open("rb") as f:
            if hashlib.file_digest(f, "sha256").hexdigest() != pins[folder]:
                raise ValueError(f"Bad TIFF digest for {path}")
        yield tifffile.imread(path, maxworkers=1)


def rays(controls, seed):
    """Recover the two in-plane axes from the exact published control rays."""
    delta = controls - seed
    rr = np.repeat(np.r_[np.arange(-64, -15, 2), np.arange(16, 65, 2)], 33)
    cc = np.tile(np.arange(-64, 65, 4), 50)
    if delta.shape != (1650, 3, 3) or not np.isfinite(delta).all():
        raise ValueError("Unexpected control coordinates")
    axes = [np.flatnonzero(np.all(delta == q[:, None, None], axis=(0, 1))) for q in (rr, cc)]
    if any(len(x) != 1 for x in axes):
        raise ValueError("Cannot identify One Point's row and column")
    row, col = (int(x[0]) for x in axes)
    return np.column_stack((rr, cc)), [row, col, 3 - row - col]


def det(u, v):
    return u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0]


def projected_depth(mesh, rays_rc):
    """Intersect complete bilinear quads with rays parallel to coordinate 2.

    The first two coordinates are in-plane coordinates, the third is signed
    depth relative to the seed. Return NaN for no hit or distinct depths.
    """
    quads = np.stack([mesh[:-1, :-1], mesh[1:, :-1], mesh[:-1, 1:], mesh[1:, 1:]], axis=2)
    quads = quads[np.isfinite(quads).all(axis=(2, 3))].astype(float)
    lo = np.full(len(rays_rc), np.inf)
    hi = np.full(len(rays_rc), -np.inf)
    center = quads[:, :, :2].mean(1)
    radius = np.linalg.norm(quads[:, :, :2] - center[:, None], axis=2).max(1)
    hits = cKDTree(rays_rc).query_ball_point(center, radius + 1.0e-6)
    lengths = np.array([len(row) for row in hits], dtype=int)
    if lengths.sum():
        ids = np.concatenate(hits).astype(int)
        a, b, d, c = np.repeat(quads, lengths, axis=0).transpose(1, 0, 2)
        e, f, g = b - a, d - a, a - b - d + c
        q = rays_rc[ids] - a[:, :2]
        # Solve q = u e + v (f + u g) in the projected plane by eliminating v.
        A, B, C = -det(e, g), det(q, g) - det(e, f), det(q, f)
        disc = B * B - 4 * A * C
        root = -0.5 * (B + np.copysign(np.sqrt(np.maximum(0.0, disc)), B))
        with np.errstate(divide="ignore", invalid="ignore"):
            roots = (np.where(abs(A) < 1.0e-12, -C / B, root / A), C / root)
        for u in roots:
            idx = np.flatnonzero((disc >= -1.0e-10) & (u >= -1.0e-6) & (u <= 1.0 + 1.0e-6))
            u = u[idx, None]
            stride = f[idx] + u * g[idx]
            vec = q[idx] - u * e[idx, :2]
            length = (stride[:, :2] ** 2).sum(1)
            v = (stride[:, :2] * vec).sum(1) / np.maximum(length, 1.0e-18)
            error = np.linalg.norm(vec - v[:, None] * stride[:, :2], axis=1)
            h = a[idx, 2] + u[:, 0] * e[idx, 2] + v * stride[:, 2]
            ok = (
                (length > 1.0e-14)
                & (error < 1.0e-5)
                & (v >= -1.0e-6)
                & (v <= 1.0 + 1.0e-6)
                & (abs(h) <= 72.0)
            )
            np.minimum.at(lo, ids[idx[ok]], h[ok])
            np.maximum.at(hi, ids[idx[ok]], h[ok])
    return np.where((hi >= lo) & (hi - lo <= 1.0e-4), lo, np.nan)


def candidate(image, seed, controls, context):
    from recto.winding.ink_trace import trace

    if image.dtype != np.uint8:
        raise ValueError("Ink Trace requires uint8. Do not silently rescale.")
    if context == "bounded":
        from .point_patch import patch

        raw = image[tuple(slice(x - 72, x + 73) for x in seed)]
        grid, axes = patch(raw)
        pts = grid[:, ::2].reshape(-1, 3)
        keep = np.abs(pts[:, axes[0]] - 72) >= 16
        pred = pts[keep] - 72 + seed
        # The published ray axes must agree with the independent CT-only prediction.
        rc, reference = rays(controls, seed)
        if reference != [int(axes[0]), int(axes[2]), int(axes[1])] or not np.array_equal(
            (pred - seed)[:, reference[:2]], rc
        ):
            raise ValueError("Check projected grid and benchmark axes")
        return pred
    if context == "shared":
        raw = image[tuple(slice(x - 72, x + 73) for x in seed)]
        if raw.shape != (145,) * 3:
            raise ValueError("Cannot extract One Point input")
        raw = np.pad(raw, (55, 56), mode="edge")
        local = np.full(3, 127)
    else:
        origin = np.clip(seed - 127, 0, np.array(image.shape) - 256)
        raw = image[tuple(slice(x, x + 256) for x in origin)]
        local = seed - origin
    rc, axes = rays(controls, seed)
    if raw.max() == raw.min():
        return np.full((len(rc), 3), np.nan)
    mesh = trace(raw, local) - local
    height = projected_depth(mesh[..., axes], rc)
    return np.column_stack((rc, height))[:, np.argsort(axes)] + seed


def cells(points):
    # Each half has 25 rows at pitch two. Decimate inside each half, so
    # there is no quad spanning the omitted central band.
    half = points.reshape(2, 25, 33, 4, 3)[:, ::2]
    corners = np.stack(
        [half[:, :-1, :-1], half[:, 1:, :-1], half[:, 1:, 1:], half[:, :-1, 1:]], axis=3
    ).reshape(-1, 4, 4, 3)
    edges = np.roll(corners, -1, axis=1)
    center = corners[:, [0, 2]].mean(axis=1, keepdims=True)
    return np.concatenate([corners, 0.5 * (corners + edges), center], axis=1)


def evaluate(labels, seed, points):
    box = tuple(slice(i - 76, i + 77) for i in seed)
    tree = cKDTree(np.argwhere(labels[box] == 1) + (seed - 76))

    def group(samples):
        valid = np.isfinite(samples).all(-1)
        safe = np.where(valid[..., None], samples, seed)
        value = labels[tuple(np.moveaxis(np.rint(safe).astype(int), -1, 0))]
        known = (valid & (value != 2)).all(1)
        worst = tree.query(safe)[0].max(axis=1)
        tests = {"projected": valid.all(1), "known": known}
        for k in (1, 2, 3):
            tests[f"within{k}"] = known & (worst <= k)
        if samples.shape[1] == 1:
            tests["on_label"] = known & (value[:, 0] == 1)
        else:
            v = samples[:, :4]
            long = (np.linalg.norm(v - np.roll(v, 1, axis=1), axis=-1) > 6.0).any(1)
            tests["long_edges"] = tests["projected"] & long
            tests["safe2"] = tests["within2"] & ~long
        groups = {}
        for name, select in (
            ("all", np.ones(len(known), bool)),
            ("fixed3", known[:, :3].all(1)),
            ("common4", known.all(1)),
        ):
            groups[name] = dict(
                n=int(select.sum()),
                **{key: ok[select].sum(0).tolist() for key, ok in tests.items()},
            )
        return groups

    return dict(points=group(points[:, None]), cells=group(cells(points)))


def aggregate(rows):
    if isinstance(rows[0], dict):
        return {key: aggregate([r[key] for r in rows]) for key in rows[0]}
    return np.sum(rows, axis=0).tolist()


def smoke():
    """Analytic interpolation, ambiguous hits, half-grid and denominator checks."""
    i, j = 2 * np.indices((65, 65)) - 64
    mesh = np.stack([i, j, i * j / 512.0], axis=-1)
    queries = np.array([[-23.0, 19.0], [64.0, 0.0], [8.0, 8.0], [0.0, 0.0]])
    np.testing.assert_allclose(projected_depth(mesh, queries), queries.prod(1) / 512.0)
    both = np.concatenate([mesh, np.full_like(mesh[:1], np.nan), mesh + [0.0, 0.0, 4.0]])
    if not np.isnan(projected_depth(both, queries)).all():
        raise ValueError("Multiple distinct intersections should be rejected")
    labels = np.zeros((161,) * 3, dtype=np.uint8)
    labels[:, :, 80] = 1
    seed = np.full(3, 80)
    grid = mesh[abs(i[:, 0]) >= 16, ::2].reshape(-1, 3)
    grid[:, 2] = 0.0
    points = np.repeat((grid + seed)[:, None], 4, axis=1)
    rays(points[:, :3], seed)
    points[0, 3] = np.nan
    result = evaluate(labels, seed, points)
    for key, n in (("points", 1650), ("cells", 768)):
        if (
            result[key]["fixed3"]["within2"] != [n, n, n, n - 1]
            or result[key]["common4"]["n"] != n - 1
        ):
            raise ValueError("Missing data must count against fixed coverage")


def audit(measured, official):
    """Require the original control counts, cube by cube, before aggregation."""
    for key, baseline in (("points", official), ("cells", official["cells"])):
        fixed, whole = measured[key]["fixed3"], measured[key]["all"]
        counts = {("total" if key == "points" else "n"): whole["n"], "matched": fixed["n"]}
        for field in baseline.keys() - counts.keys() - {"cells"}:
            if field == "within2_all":
                counts[field] = whole["within2"][:3]
            else:
                counts[field] = (whole if field == "long_edges" else fixed)[field][:3]
        if any(baseline[k] != v for k, v in counts.items()):
            raise ValueError(f"{key} controls disagree with the upstream scorer")


def run(ref, manifest, name, cache, context):
    records = {}
    for cube, pins in sorted(manifest.items()):
        ct, labels = read_pair(cache, cube, pins)
        records[cube] = None
        if name == "second" and (ct.shape != (320,) * 3 or ct.shape != labels.shape):
            continue
        seed = ref.choose(labels)
        if seed is None:
            continue
        controls = ref.predict(ct, seed)
        extra = candidate(ct, seed, controls, context)
        records[cube] = evaluate(labels, seed, np.concatenate([controls, extra[:, None]], 1))
        audit(records[cube], ref.score(labels, seed, controls))
    usable = [x for x in records.values() if x is not None]
    totals = aggregate(usable)
    counts = [totals[key]["fixed3"] for key in ("points", "cells")]
    actual = (len(records), len(usable), *[[q["n"], *q["within2"][:3]] for q in counts])
    if actual != EXPECTED[name]:
        raise ValueError(f"Control reproduction failed on {name}: {actual}")
    from recto.winding import ink_field, ink_trace

    files = [Path(m.__file__) for m in (ink_field, ink_trace)] + [Path(__file__)]
    if context == "bounded":
        from . import point_patch

        files = [Path(point_patch.__file__), Path(__file__)]
    packages = {}
    for package in ("numpy", "scipy", "tifffile", "imagecodecs"):
        try:
            packages[package] = version(package)
        except PackageNotFoundError:
            packages[package] = None
    return dict(
        revision=REVISION,
        context=context,
        methods=METHODS if context != "bounded" else METHODS[:3] + ["point_patch"],
        set=name,
        packages=packages,
        sha256={p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in files},
        totals=totals,
        cubes=records,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path, nargs="?")
    parser.add_argument("cache", type=Path, nargs="?")
    parser.add_argument(
        "--self-check", action="store_true", help="Only run synthetic geometry checks"
    )
    parser.add_argument("--context", choices=["shared", "native", "bounded"], default="shared")
    parser.add_argument("--set", choices=["first", "second", "both"], default="both")
    args = parser.parse_args()
    smoke()
    if args.self_check:
        print("Synthetic checks passed")
        raise SystemExit
    if not (args.reference and args.cache):
        parser.error("Supply a trusted local One Point checkout and an authorized TIFF cache")
    reference, manifests = load_reference(args.reference)
    for group, pins in manifests.items():
        if args.set in (group, "both"):
            print(
                json.dumps(run(reference, pins, group, args.cache, args.context), allow_nan=False),
                flush=True,
            )
