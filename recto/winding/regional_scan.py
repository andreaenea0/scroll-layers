"""Cross-check a partial PHerc. 139 proposal on the January and April raw acquisitions."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.spatial.distance import cdist

from recto.stack.blocks import Grid, coordinates
from recto.stack.input import Scan, measure

from .data import read_xyz, sha, source_file
from .evaluate import baselines, distances
from .fine import FINE, connected, hits, ridges, split, triangles
from .fine import profiles as april
from .physical import crossings
from .regional import propose
from .solver import faces, grid, incident, inside
from .transverse import bands, profiles

JANUARY = "PHerc0139/volumes/20260102150214-2.399um-0.2m-78keV-masked.zarr/1"
TRANSFORM = "PHerc0139/transforms/20260102150214-to-20250728140407-r2/fit/transform.json"
EXTRA = "PHerc0139/segments/20260422000000-title_2026042222_zmid_flatboi/mesh/20260422000000-on-20250728140407-9.362um-t2.tifxyz"
TRANSFORM_SHA = "07879b588bd883d45722d11a1d7fabd291938eef9e7a96da45adba8e6d749db2"
EXTRA_SHA = "b5d7a600f22df9b8d9a9c69a01c631027122c693e51a65463ad3ee1e68bd429c"


def warp(x, transform):
    """Fixed XYZ -> moving XYZ using the released inverse thin-plate coefficients."""
    tr = np.asarray(transform["transformation_matrix"])
    y = (x - tr[:, 3]) @ np.linalg.inv(tr[:, :3]).T
    adj = transform["deformation"]["inverse"]
    center = np.asarray(adj["centre"])
    scale = adj["scale"]
    control = (np.asarray(adj["control_points"]) - center) / scale
    poly = np.asarray(adj["affine"])
    weight = np.asarray(adj["weights"])
    for k in range(0, len(x), 8000):
        norm = (x[k : k + 8000] - center) / scale
        y[k : k + 8000] += poly[0] + norm @ poly[1:] - cdist(norm, control) @ weight
    return y


def january(v, p, d, t):
    """Sample registered ray endpoints, then interpolate linearly along the short ray."""
    data = source_file(TRANSFORM, v.cache, True).read_bytes()
    if hashlib.sha256(data).hexdigest() != TRANSFORM_SHA:
        raise ValueError("Check transform revision")
    transform = json.loads(data)
    g = Grid(JANUARY, v.cache)
    x = np.arange(-8.0, 88.0, 0.5)
    V = np.zeros((len(p), len(x)), np.float16)
    valid = np.zeros(len(p), bool)
    order = np.argsort(p[:, 2], kind="stable")
    for start in range(0, len(order), 12000):
        ix = order[start : start + 12000]
        lo = warp(p[ix] - d[ix] * 8.0, transform)
        hi = warp(p[ix] + d[ix] * (t[ix] + 8.0)[:, None], transform)
        delta = (hi - lo) / (t[ix] + 16.0)[:, None]
        valid[ix] = (
            (lo > 8)
            & (lo < np.array(g.shape)[::-1] * 2 - 8)
            & (hi > 8)
            & (hi < np.array(g.shape)[::-1] * 2 - 8)
        ).all(1)
        ids = np.flatnonzero(valid[ix])
        ids = ids[np.argsort(lo[ids, 2])]
        r, j = np.where(x[None, :] < (t[ix[ids], None] + 8.0))
        pt = ids[r]
        pos = (lo[pt] + delta[pt] * (x[j] + 8.0)[:, None] + 0.5) / 2 - 0.5
        V[ix[pt], j] = coordinates(g, pos)
    valid &= ((V > 0) | (x[None, :] < 0) | (x[None, :] > t[:, None])).all(1)
    return dict(valid=valid, fine=V, offsets=x)


def meshes(v):
    regular = [(v.grid(k)[0], 32 if k == 50 else 4) for k in range(23, 60)]
    for x in "xyz":
        source_file(EXTRA + "/" + x + ".tif", v.cache, True)
    extra = read_xyz(v.cache / EXTRA)
    if sha(extra) != EXTRA_SHA:
        raise ValueError("Check ancillary mesh revision")
    return regular + [(extra, 4)]


def clear_faces(meshes, q, rows, cols):
    """Resolve triangles by subdivision. Reject any unresolved quad."""
    tr = triangles(q, rows, cols).reshape(-1, 3, 3)
    ids = np.arange(len(tr)) // 2
    keep = np.ones(len(rows), bool)
    steps = []
    tol = 0.000001
    for level in range(5):
        ctr = tr.mean(1)
        radius = np.linalg.norm(tr - ctr[:, None, :], axis=-1).max(1)
        # Distance to a set is 1-Lipschitz. Every point in the triangle
        # lies at most 'radius' from the centroid used for the query.
        delta = np.full(len(ctr), np.inf)
        for mesh, cut in meshes:
            check = np.flatnonzero(delta > tol)
            if len(check):
                delta[check] = np.minimum(delta[check], distances(ctr[check], mesh) - cut)
        failed = delta <= tol
        keep[ids[failed]] = False
        need = keep[ids] & (delta - radius <= tol)
        safe = keep.copy()
        safe[ids[need]] = False
        steps.append([level, len(tr), int(failed.sum()), int(safe.sum()), int(need.sum())])
        if level == 4 or not need.any():
            break
        tr = split(tr[need])
        ids = np.repeat(ids[need], 4)
    return safe, steps


def outside(v, f, q):
    a = f["active"]
    t = f["span"][a].astype(float)
    p = f["Q"][a].astype(float)
    d = f["N"][a].astype(float)
    Z = crossings(p - 10 * d, d, t + 20, v.grid(50)[0]) - 10
    paired = np.isfinite(Z)
    z = crossings(p, d, t, q)
    gap = (~paired) & inside(q)[a] & np.isfinite(z)
    pool = meshes(v)
    delta = np.full(len(p), np.inf)
    for mesh, cut in pool:
        ix = gap & (delta > 0)
        if ix.any():
            delta[ix] = np.minimum(delta[ix], distances(q[a][ix], mesh) - cut)
    distant = gap & (delta > 1e-6)
    r, c = np.where(faces(np.where(grid(a, distant)[..., None], q, -1)))
    good, steps = clear_faces(pool, q, r, c)
    table = dict(
        outside=int(gap.sum()),
        distant=int(distant.sum()),
        subdivision=steps,
        kept=connected(q, r, c, good),
    )
    return dict(p=p, d=d, t=t, z=z, paired=paired, r=r[good], c=c[good]), table


def matches(b, h):
    t = b["t"]
    # bands() uses a stricter <50 valley test and counts peaks near both flanks.
    k = bands(b, dict(V=h["fine"], X=h["offsets"], valid=h["valid"]))
    k["usable"] = h["valid"]
    k["ridges65"] = ridges(h["fine"], t, h["offsets"], 65)
    k["x"] = h["offsets"]
    return k


def check(f, q, b, raw, other, methods):
    a = f["active"]
    z = b["z"]
    r, c = b["r"], b["c"]
    screen = np.zeros(np.array(a.shape) - 1, bool)
    screen[r, c] = True
    whole = incident(screen)[a]
    valid = raw["usable"] & other["usable"]

    def hit(zz):
        return (
            valid
            & hits(zz, raw["ridges65"], raw["x"], 4.0)
            & hits(zz, other["ridges65"], other["x"], 4.0)
        )

    agreed = valid & raw["hit"] & other["hit"]
    strict = agreed & raw["both"] & other["both"] & ~raw["rival"] & ~other["rival"]
    same = agreed & (abs(raw["peak"] - other["peak"]) <= 2)
    filters = dict(
        valid=valid,
        valley65=hit(z),
        valley50=agreed,
        matched=same,
        exclusive=strict,
        exclusive_matched=strict & same,
    )
    cells = {}
    for name, w in filters.items():
        use = faces(np.where(grid(a, w)[..., None], q, -1))
        cells[name] = connected(q, r, c, use[r, c])
    sides = {}
    for key, g in [("clear", whole), ("published", b["paired"] & np.isfinite(z))]:
        use = valid & g
        rows = {}
        for name, zz in methods.items():
            rows[name] = [int((use & np.isfinite(zz)).sum()), int((use & hit(zz)).sum())]
        sides[key] = dict(
            total=int(g.sum()),
            valid=int(use.sum()),
            methods=rows,
            filters={k: int((use & w).sum()) for k, w in filters.items()},
        )
    return dict(profiles=sides, cells=cells)


def controls(f, b, vc):
    alt = baselines(f)
    if vc is not None:
        for side, j in (("out", 49), ("in", 51)):
            alt["vc_" + side] = read_xyz(vc / f"{j}-{side}-1.tifxyz")
    z = {k: crossings(b["p"], b["d"], b["t"], q) for k, q in alt.items()}
    z["regional"] = b["z"]
    return z


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path, help="New JSON report")
    parser.add_argument("--fetch", required=True, type=Path, help="Public Zarr cache")
    parser.add_argument("--m7", type=Path, help="Optional complete M7 Zarr")
    parser.add_argument("--vc", type=Path, help="Optional native controls")
    parser.add_argument("--april", action="store_true", help="Also measure the April scan")
    args = parser.parse_args()
    if args.out.exists():
        parser.error("Use a new report")
    v = Scan(139, args.fetch, online=True, m7=args.m7)
    f = measure(v, 49, 51, 1)[0]
    q = propose(f)[0]["regional"]
    b, table = outside(v, f, q)
    methods = controls(f, b, args.vc)
    print(json.dumps(table), flush=True)
    ct = profiles(v, None, b, False)
    raw = matches(b, dict(fine=ct["V"], offsets=ct["X"], valid=ct["valid"]))
    fine = matches(b, january(v, b["p"], b["d"], b["t"]))
    table["january"] = check(f, q, b, raw, fine, methods)
    if args.april:
        fine = matches(b, april(Grid(FINE, args.fetch), f))
        table["april"] = check(f, q, b, raw, fine, methods)
    text = json.dumps(table, indent=2, allow_nan=False)
    args.out.write_text(text + "\n", encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
