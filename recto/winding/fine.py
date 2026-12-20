"""Cross-check a PHerc. 139 prediction on a second raw CT acquisition."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter1d, label

from recto.stack.blocks import Grid, coordinates
from recto.stack.material import find_ridges, hits, whole_faces

from .data import PLAN, measure, read_xyz, source_mesh
from .evaluate import baselines, distances
from .physical import crossings
from .restore import dataset
from .solver import area_map, dot, faces, grid, inside, unit

# Moving L0 ZYX to fixed L0 ZYX, as used in the PHerc. 139 physical audit.
TO_LOW = np.array(
    [
        [0.12085535, -0.00078091, 0.0013823, 3568.1762],
        [-0.00085218, -0.12078445, 0.00451766, 5538.5708],
        [0.00133953, -0.00451766, -0.12078445, 5190.5926],
    ]
)
TO_HIGH = np.linalg.inv(TO_LOW[:, :3])
FINE = "PHerc0139/volumes/20260413113053-1.129um-0.2m-59keV-masked.zarr/2"


def fine_zyx(xyz):
    """Transform native fixed XYZ points to level-2 moving voxel centers."""
    return ((xyz[..., ::-1] - TO_LOW[:, 3]) @ TO_HIGH.T + 0.5) / 4 - 0.5


def sample_profiles(g, p, d, first, last, start, stop, margin):
    """Sample from first to last, retaining a margin for the smoothing filter."""
    u = fine_zyx(p)
    direction = fine_zyx(p + d) - u
    valid = np.isfinite(first) & np.isfinite(last) & (last > first)
    for t in (first - margin, last + margin):
        a = u + direction * t[:, None]
        valid &= ((a >= 1) & (a < np.array(g.shape) - 2)).all(1)
    ids = np.flatnonzero(valid)
    ids = ids[np.argsort(u[ids, 0])]
    offsets = np.arange(start, stop, 0.5)
    v = np.zeros((len(p), len(offsets)), np.float16)
    for k in range(0, len(ids), 13000):
        ix = ids[k : k + 13000]
        y, x = np.where(offsets[None, :] < (last[ix] - first[ix] + margin)[:, None])
        j = ix[y]
        pos = u[j] + direction[j] * (offsets[x] + first[j])[:, None]
        v[j, x] = coordinates(g, np.ascontiguousarray(pos[:, ::-1]))
    span = last - first
    valid &= ((v > 0) | (offsets[None, :] < 0) | (offsets[None, :] > span[:, None])).all(1)
    return dict(valid=valid, offsets=offsets, fine=v, span=span)


def profiles(g, f, shift=0.0):
    a = f["active"]
    p = f["Q"][a].astype(float)
    p[:, 0] += shift
    n = f["N"][a].astype(float)
    t = f["span"][a].astype(float)
    return sample_profiles(g, p, n, np.zeros_like(t), t, -8.0, 88.0, 8.0)


def ridges(y, span, x, low):
    return find_ridges(y.astype(np.float32), span, x, 90, low, clear=6.0, sigma=0.65, minwidth=1.5)


def audit(b, z, f, q, subset=None):
    valid, x, t = b["valid"].copy(), b["offsets"], b["span"]
    if subset is not None:
        valid &= subset
    out = {"rays": int(valid.sum())}
    for cutoff in (50, 65, 80):
        r = ridges(b["fine"], t, x, cutoff)
        stats = {"any": int((valid & r.any(1)).sum())}
        for k, d in z.items():
            support = hits(d, r, x, 4) & valid
            stats[k] = int(support.sum())
            if k == "review":
                stats["whole_faces"] = whole_faces(f, q, support, 9.362)
                stats["both_sides"] = int(
                    (valid & hits(d - 1.6, r, x, 4) & hits(d + 1.6, r, x, 4)).sum()
                )
                stats["near2"] = int((valid & hits(d, r, x, 2)).sum())
        out[str(cutoff)] = stats
    return out


def methods(volumes, i, folder, vc):
    f, _ = measure(i - 1, i + 1, volumes)
    q = baselines(f)
    for k in ("review", "supported"):
        q[k] = read_xyz(folder / (k + ".tifxyz"))
    if q["review"].shape != f["Q"].shape:
        raise ValueError("Check proposal shape and input windings")
    q["published"] = source_mesh(i, volumes)[0]
    if vc is not None:
        for side, j in (("out", i - 1), ("in", i + 1)):
            q["vc_" + side] = read_xyz(vc / f"{j}-{side}-d")
    a = f["active"]
    z = {k: crossings(f["Q"][a], f["N"][a], f["span"][a], m) for k, m in q.items()}
    return f, q["review"], z


def screen(volumes, f, q, b):
    """Apply the peak, depth and five-mesh clearance tests at original vertices."""
    a = f["active"]
    t = b["span"]
    pos = q[a]
    depth = dot(pos - f["Q"][a].astype(float), f["N"][a].astype(float))
    r = ridges(b["fine"], t, b["offsets"], 50)
    good = b["valid"] & inside(q)[a] & (depth >= 5) & (depth <= t - 5)
    good &= hits(depth, r, b["offsets"], 4)
    for k in range(44, 49):
        ids = np.flatnonzero(good)
        if not len(ids):
            break
        good[ids] &= distances(pos[ids], source_mesh(k, volumes)[0]) > 4
    keep = grid(a, good)
    return np.where(faces(np.where(keep[..., None], q, -1)))


def triangles(q, r, c):
    verts = np.stack([q[r, c], q[r + 1, c], q[r + 1, c + 1], q[r, c + 1]], axis=1)
    return verts[:, [[0, 1, 2], [0, 2, 3]]].astype(float)


def split(tr):
    a, b, c = np.moveaxis(tr, 1, 0)
    x, y, z = (a + b) * 0.5, (b + c) * 0.5, (c + a) * 0.5
    parts = [(a, x, z), (b, y, x), (c, z, y), (x, y, z)]
    return np.stack([np.stack(xx, axis=1) for xx in parts], axis=1).reshape(-1, 3, 3)


def connected(q, r, c, keep):
    field = np.zeros(np.array(q.shape[:2]) - 1, dtype=float)
    field[r, c] = keep
    w = area_map(q) * field
    reg, count = label(w > 0)
    weights = np.bincount(reg.ravel(), weights=w.ravel())[1:]
    return [
        int(np.sum(keep)),
        round(float(w.sum()), 5),
        int(count),
        round(float(weights.max(initial=0)), 5),
        int((reg == (1 + weights.argmax())).sum()) if len(weights) else 0,
    ]


def clearance(volumes, q, rows, cols):
    """Resolve triangles by subdivision. Reject any unresolved quad."""
    tr = triangles(q, rows, cols).reshape(-1, 3, 3)
    ids = np.arange(len(tr)) // 2
    keep = np.ones(len(rows), bool)
    steps = []
    tol = 4.000001
    meshes = [source_mesh(i, volumes)[0] for i in range(23, 60)]
    for level in range(5):
        ctr = tr.mean(1)
        radius = np.linalg.norm(tr - ctr[:, None, :], axis=-1).max(1)
        # Distance to a set is 1-Lipschitz. Every point in the triangle
        # lies at most 'radius' from the centroid used for the query.
        delta = np.full(len(ctr), np.inf)
        for mesh in meshes:
            check = np.flatnonzero(delta > tol)
            if len(check):
                delta[check] = np.minimum(delta[check], distances(ctr[check], mesh))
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


def interior(volumes, g, f, q, r, c):
    """Test 32 equal-area subtriangle centroids in each complete quad."""
    weights = split(split(np.eye(3)[None])).mean(1)

    def interp(data):
        tri = triangles(data, r, c)
        return (weights @ tri).reshape(-1, tri.shape[-1])

    direction = unit(interp(f["N"]))
    p = interp(q)
    base = interp(f["Q"])
    est = interp(f["span"][..., None]).ravel()
    lower = dot(p - base, direction)
    upper = est - lower
    z0 = crossings(p, -direction, np.maximum(2 * lower, 1), source_mesh(45, volumes)[0])
    z1 = crossings(p, direction, np.maximum(2 * upper, 1), source_mesh(47, volumes)[0])
    ok = (z0 > 0) & (z1 > 0) & (z0 + z1 < 83) & (np.abs(z0 - lower) < 6) & (np.abs(z1 - upper) < 6)
    b = sample_profiles(
        g, p, direction, np.where(ok, -z0, np.nan), np.where(ok, z1, np.nan), -5.0, 88.0, 5.0
    )
    b["depth"] = z0
    return b


def check_interior(b, q, r, c, stay):
    out = {}
    x = b["offsets"]
    for cutoff, eps in ((50, 4.0), (65, 4.0), (50, 2.4)):
        tags = []
        for i in range(0, len(b["fine"]), 16000):
            sl = slice(i, i + 16000)
            z, t = b["depth"][sl], b["span"][sl]
            v = b["fine"][sl].astype(np.float32)
            ok = b["valid"][sl]
            good = ok & hits(z, ridges(v, t, x, cutoff), x, eps)
            y = gaussian_filter1d(v, 1.3, axis=1, mode="nearest")
            left = ((y >= 90) & (np.abs(x[None, :]) <= 3.0)).any(1)
            right = ((y >= 90) & (np.abs(x[None, :] - t[:, None]) <= 3.0)).any(1)
            tags.append(np.stack([ok, good, good & left & right]))
        val = np.hstack(tags).reshape(3, len(r), 32)
        result = [int(a[stay].sum()) for a in val]
        for j in (1, 2):
            h = val[j].sum(1)
            for k in (16, 24, 28, 32):
                result.append([j, k, *connected(q, r, c, stay & (h >= k))])
        out[f"low{cutoff}_eps{eps:g}"] = result
    return out


def dense(volumes, g, f, q, b, patch=False):
    r, c = screen(volumes, f, q, b)
    if not len(r):
        return {"screened": 0}
    stay, steps = clearance(volumes, q, r, c)
    sampled = interior(volumes, g, f, q, r, c)
    result = dict(
        screened=len(r),
        subdivision=steps,
        clear=connected(q, r, c, stay),
        samples=check_interior(sampled, q, r, c, stay),
    )
    if patch:
        from .transverse import compare

        result["patch"] = compare(volumes, g, f, q, r, c, stay)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    choices = (46, *PLAN["evaluation"]["development"], *PLAN["evaluation"]["test"])
    parser.add_argument("index", type=int, choices=choices, help="Target winding")
    parser.add_argument("proposal", type=Path, help="Directory containing review and supported")
    parser.add_argument("out", type=Path, help="New directory for scores")
    parser.add_argument("--vc", type=Path, help="Neighbor outputs for this winding")
    parser.add_argument("--fetch", type=Path, required=True, help="Cache for both acquisitions")
    parser.add_argument("--m7", type=Path, help="Optional complete M7 store")
    parser.add_argument("--shift", action="store_true", help="Repeat with a 128-voxel X shift")
    parser.add_argument("--dense", action="store_true", help="Interior tests on 45 to 47 only")
    parser.add_argument("--patch", action="store_true", help="Densely cross-check both raw scans")
    args = parser.parse_args()
    if args.patch:
        args.dense = True
    if args.dense and args.index != 46:
        parser.error("--dense is specific to the study interval 45 to 47")
    args.out.mkdir(parents=True)
    args.offline = None
    v = dataset(args)
    f, q, z = methods(v, args.index, args.proposal, args.vc)
    g = Grid(FINE, args.fetch)
    if g.shape != (4825, 8993, 8080) or g.n != 128:
        raise ValueError("Check second acquisition")
    b = profiles(g, f)
    result = dict(index=args.index, raw=audit(b, z, f, q))
    if args.shift:
        moved = profiles(g, f, 128.0)
        result["paired"] = audit(b, z, f, q, moved["valid"])
        result["null"] = audit(moved, z, f, q, b["valid"])
    if args.dense:
        result["dense"] = dense(v, g, f, q, b, args.patch)
    (args.out / "fine.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(json.dumps([args.index, result["raw"]]))


if __name__ == "__main__":
    main()
