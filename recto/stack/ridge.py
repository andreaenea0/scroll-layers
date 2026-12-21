"""Resolve the material profile within each triangle of a one-sheet proposal.

CT is sampled on a grid three times finer in each axis. A displacement is
estimated along the interpolated bracket direction. The supplied meshes are
unchanged. This returns a new candidate that can still follow a different ply.
"""

import argparse
import hashlib
import json
import time
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter, gaussian_filter1d

from recto.stack.input import SCANS, measure, scan
from recto.stack.trace import area
from recto.winding.data import sample, save, sha
from recto.winding.evaluate import baselines
from recto.winding.regional import propose
from recto.winding.restore import inputs
from recto.winding.solver import (
    check,
    describe,
    faces,
    grid,
    inside,
    prune,
    restore,
    unit,
)

STEP = 3
AXIS = np.arange(-11, 12, dtype=np.float32)


def divide(q, d, step=STEP):
    """Refine the two triangles split along (0,0) to (1,1) of complete cells."""
    h, w = q.shape[:2]
    ok = np.zeros(((h - 1) * step + 1, (w - 1) * step + 1), bool)
    rows, cols = np.where(faces(q))
    for i in range(step + 1):
        for j in range(step + 1):
            ok[rows * step + i, cols * step + j] = True
    rr, cc = np.where(ok)
    r = np.minimum(rr // step, h - 2)
    c = np.minimum(cc // step, w - 2)
    u = (rr - r * step).astype(np.float32) / step
    v = (cc - c * step).astype(np.float32) / step
    weights = [
        (0, 0, 1 - np.maximum(u, v)),
        (1, 1, np.minimum(u, v)),
        (1, 0, np.maximum(u - v, 0)),
        (0, 1, np.maximum(v - u, 0)),
    ]

    def linear(field):
        return sum(field[r + i, c + j] * a[:, None] for i, j, a in weights)

    return ok, linear(q), unit(linear(d))


def gather(data, p, d):
    """Fetch native trilinear intensities in bounded batches sorted by Z."""
    if not (np.isfinite(p).all() and (p > 0).all() and (np.linalg.norm(d, axis=1) > 0.999).all()):
        raise ValueError("Invalid position or direction in a complete cell")
    order = np.argsort(p[:, 2], kind="stable")
    values = np.empty((len(p), len(AXIS)), np.float16)
    for start in range(0, len(order), 65000):
        ix = order[start : start + 65000]
        pos = p[ix, None, :].astype(float) + d[ix, None, :].astype(float) * AXIS[None, :, None]
        values[ix] = sample(data, "raw", pos)
    return values


def pool(ok, values):
    """Blur in depth and then spatially, normalizing the mask near holes."""
    if values.shape != (int(ok.sum()), len(AXIS)) or not np.isfinite(values).all():
        raise ValueError("Unexpected CT profile array")
    sm = gaussian_filter1d(values.astype(np.float32), 0.95, axis=1, mode="nearest")

    def spatial(a):
        return gaussian_filter(a, 0.34 * STEP, mode="constant", truncate=3)

    norm = np.maximum(0.001, spatial(ok.astype(np.float32)))
    out = np.empty_like(sm)
    a = np.zeros_like(norm)
    for i in range(len(AXIS)):
        a[ok] = sm[:, i]
        out[:, i] = (spatial(a) / norm)[ok]
    return out


def locate(profiles):
    """Balance a bright ridge and a lower-attenuation band just inside it."""
    x = np.arange(-6.0, 6.01, 0.5, dtype=np.float32)

    def value(offset):
        v = x + offset - AXIS[0]
        j = np.floor(v).astype(int).clip(0, len(AXIS) - 2)
        return profiles[:, j] * (1 - (v - j)[None, :]) + profiles[:, j + 1] * (v - j)[None, :]

    score = 0.65 * value(0.60) + 0.35 * value(1.3) - 0.65 * value(-4.25) - 2.0 * x**2
    j = score.argmax(1).clip(1, len(x) - 2)
    i = np.arange(len(j))
    y0, y1, y2 = [score[i, j + t] for t in [-1, 0, 1]]
    delta = 0.5 * (y2 - y0) / np.maximum(0.001, 2 * y1 - y0 - y2)
    return x[j] + np.clip(delta, -1.0, 1.0) * (x[1] - x[0])


def refine(f, q, data, *, profiles=None):
    """Return coarse control, fine proposal, original tessellation and report.

    Supply previously sampled profiles only for an exact replay of these same
    vertices, orientations and volume. The command always reads the CT.
    """
    ok, p, d = divide(q, f["N"])
    if len(p) == 0:
        raise ValueError("No complete quadrilateral in this proposal")
    if profiles is None:
        profiles = gather(data, p, d)
    sm = pool(ok, profiles)
    z = np.concatenate([locate(sm[j : j + 25000]) for j in range(0, len(sm), 25000)])
    base = grid(ok, p.astype(np.float32), -1)
    raw = grid(ok, (p + z[:, None] * d).astype(np.float32), -1)
    coarse = prune(raw[::STEP, ::STEP].copy(), f["Q"])
    fine = prune(raw, base)
    invalid, counts = check(raw, base)
    report = dict(
        sample_points=len(p),
        samples_sha256=hashlib.sha256(profiles.astype("<f2").tobytes()).hexdigest(),
        offset_percentiles_5_50_95=np.percentile(z, [5, 50, 95]).round(5).tolist(),
        initial_quads=counts[0],
        initial_nonpositive=counts[1],
        initial_flagged=int(invalid.sum()),
        removed_quads=counts[0] - int(faces(fine).sum()),
    )
    return coarse, fine, base, report


def seed(f, regional=False):
    if regional:
        variants, report = propose(f)
        return variants.get("regional", np.full_like(f["Q"], -1)), report
    q, _, report = restore(f)
    # The single-sheet report's areas use PHerc. 139 spacing.
    return q, {k: report[k] for k in ("rays", "peaks", "rate", "accepted")}


def describe_mesh(q, reference, data):
    r = describe(q, reference)
    r["cm2"] = round(area(q, data.pitch), 5)
    r["xyz_sha256"] = sha(q)
    return r


def trace(
    data,
    inner,
    outer,
    folder,
    regional=False,
    controls=False,
    local=False,
    *,
    duplicate_46=False,
    guard_hits=False,
):
    folder = Path(folder)
    if folder.exists():
        raise FileExistsError(folder)
    if regional and data.number != 139:
        raise ValueError("Regional selection uses PHerc. 139 area units")
    if duplicate_46 and (data.number, inner, outer) != (139, 46, 47):
        raise ValueError("The adjacent-label exception is specific to PHerc. 139 w046 and w047")
    if not duplicate_46 and outer != inner + 2:
        raise ValueError("Use two flanks separated by two in the catalogue")
    start = time.monotonic()
    f, scale, receipt = measure(data, inner, outer, 1)
    q, selection = seed(f, regional)
    if local and regional:
        raise ValueError("Choose local peaks for a full gap or use regional selection")
    if local and faces(q).any():
        q = prune(baselines(f)["local"], f["Q"])
    report = dict(inputs=receipt, regional=regional, local=local, selection=selection, surfaces={})
    if duplicate_46:
        report["duplicate_46"] = True
    if faces(q).any():
        coarse, fine, base, diagnostics = refine(f, q, data)
        report["profile"] = diagnostics
        report["raw"] = data.keys["raw"]
        report["ct_chunks"] = len(data.used.get("raw", set()))
        items = {"ridge": (fine, base, [STEP * s for s in scale])}
        if guard_hits:
            from recto.stack.guard import guard

            cleaned, report["guard"] = guard(f, fine)
            items["guarded"] = (cleaned, base, [STEP * s for s in scale])
        if controls:
            items.update(coarse=(coarse, f["Q"], scale), original=(q, f["Q"], scale))
    else:
        items = {}
    folder.mkdir(parents=True)
    for name, (mesh, ref, pitch) in items.items():
        desc = describe_mesh(mesh, ref, data)
        if desc["flagged"]:
            raise ValueError("A distorted face survived pruning")
        if inside(mesh).any():
            save(folder / (name + ".tifxyz"), mesh, pitch, data.plan["volume"])
            report["surfaces"][name] = desc
    report["seconds"] = round(time.monotonic() - start, 2)
    (folder / "report.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scroll", type=int, choices=SCANS)
    parser.add_argument("inner", type=int)
    parser.add_argument("outer", type=int)
    parser.add_argument("out", type=Path)
    parser.add_argument(
        "--regional", action="store_true", help="Select partial support in PHerc. 139"
    )
    parser.add_argument("--local", action="store_true", help="Refine a pruned local peak proposal")
    parser.add_argument("--controls", action="store_true", help="Also write two coarse meshes")
    parser.add_argument(
        "--ct", type=Path, help="Complete native CT Zarr root. Missing chunks count as zero."
    )
    parser.add_argument(
        "--duplicate-46",
        action="store_true",
        help="Test one missing sheet specifically between PHerc. 139 labels 46 and 47",
    )
    parser.add_argument(
        "--guard",
        action="store_true",
        help="Also write a conservative mesh without repeated hits on the test rays. Build output_hits.so first.",
    )
    inputs(parser)
    args = parser.parse_args()
    data = scan(args)
    if args.ct:
        data.local["raw"] = args.ct
    if str(args.inner) not in data.plan["meshes"] or str(args.outer) not in data.plan["meshes"]:
        parser.error("Choose two registered grids in the same scan")
    print(
        json.dumps(
            trace(
                data,
                args.inner,
                args.outer,
                args.out,
                args.regional,
                args.controls,
                args.local,
                duplicate_46=args.duplicate_46,
                guard_hits=args.guard,
            ),
            indent=2,
            allow_nan=False,
        )
    )


if __name__ == "__main__":
    main()
