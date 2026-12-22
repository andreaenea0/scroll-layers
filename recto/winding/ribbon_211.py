# SPDX-License-Identifier: MIT
"""Fixed single-click study. Keep geometry references out of the CT fit."""
import argparse, json, hashlib
from pathlib import Path
import numpy as np
from .ribbon_focus import QuarterScan, fit, save, graph

SCAN = "https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0211/volumes/20250821151803-9.362um-1.2m-113keV-masked.zarr"
COLUMNS = (120, 330, 490, 700, 780, 940, 1120, 1300)
ROWS = (80, 20)


def reference(mesh):
    from . import folio_211 as f

    v = np.stack([f.checked(mesh / (k + ".tif"), h) for k, h in zip("xyz", f.MESH_HASH)], -1)
    r = np.stack([f.section(v, z, f.COLS)[:, :2] for z in f.ZS])
    return np.dstack([r, np.broadcast_to(f.ZS[:, None], r.shape[:2])])


def points(ref):
    return [np.rint(ref[i, j]).astype(int).tolist() for i in ROWS for j in COLUMNS]


def run(scan, marks, out):
    expected = json.loads(marks.read_bytes())
    if np.shape(expected) != (16, 3):
        raise ValueError("Check marks")
    for idx, xyz in enumerate(expected):
        dest = out / str(idx)
        if (dest / "control.npy").is_file():
            continue
        if dest.exists():
            raise FileExistsError("Incomplete fit at " + str(dest))
        mark = np.array(xyz[::-1])
        ct, origin, count = scan.stage(mark)
        result = fit(ct, origin, mark)
        cfg = result["info"]["camera"]
        control = graph.fit(ct, origin, 4, cfg)["graph"]
        result["info"].update(
            blocks=count, source=scan.base, ct_sha256=hashlib.sha256(ct.tobytes()).hexdigest()
        )
        save(dest, scan.volume, result)
        with (dest / "control.npy").open("xb") as f:
            np.save(f, control, allow_pickle=False)


def measure(v, dist, small, far, frame, h, valid):
    grid = frame.mesh(h)
    uv = (v - frame.center) @ frame.axes.T
    where = (uv[:, :2] - frame.lo) / 4
    if np.min(where) < -1.0e-6 or (where > np.array(frame.shape) - 1 + 1.0e-6).any():
        raise ValueError("Outside chart")
    # Require valid support locally AND measure on the actual retained triangles.
    ok = graph.interp(valid.astype("f"), where) >= 1 - 1.0e-6
    e = np.abs(graph.interp(h, where) - uv[:, 2])
    e[~ok] = np.inf
    # Invalidate any cell touching a hole.
    adj = valid[1:, 1:] & valid[:-1, 1:] & valid[1:, :-1] & valid[:-1, :-1]
    d = retained(v, grid, adj)
    d[~ok] = np.inf
    if np.any(np.isnan(d)):
        raise ValueError("NaN distance")

    def count(m):
        return dict(
            n=int(m.sum()),
            hits=int((d[m] <= 4).sum()),
            depth_hits=int((e[m] <= 4).sum()),
            bad=int((d[m] >= 9).sum()),
            missing=int((~ok[m]).sum()),
        )

    return dict(all=count(dist <= 384), near=count(small), far=count(far))


def retained(v, g, adj):
    # Same 16-cell distance as loupe_211, evaluated on retained cells only.
    from scipy.spatial import cKDTree

    cells = np.stack((g[:-1, :-1], g[1:, :-1], g[:-1, 1:], g[1:, 1:]), -2)[adj]
    if len(cells) < 16:
        raise ValueError("Too few valid faces")
    tree = cKDTree(cells.mean(1))
    out = []

    def dot(u, v):
        return np.sum(u * v, -1)

    for x in np.array_split(v, max(1, len(v) // 1800)):
        a, b, c, d = cells[tree.query(x, k=16)[1]].transpose(2, 0, 1, 3)
        p = x[:, None, :]

        def edge(i, j):
            q = j - i
            z = np.clip(dot(p - i, q) / np.maximum(dot(q, q), 1.0e-10), 0, 1)
            r = p - i - z[..., None] * q
            return dot(r, r)

        def tri(i, j, k):
            n = np.cross(j - i, k - i)
            area = dot(n, n)
            good = area > 1.0e-8
            for u, w in [(i, j), (j, k), (k, i)]:
                good &= dot(np.cross(w - u, p - u), n) >= 0
            return np.minimum.reduce(
                [
                    np.where(good, dot(n, p - i) ** 2 / np.maximum(area, 1.0e-8), np.inf),
                    edge(i, j),
                    edge(j, k),
                    edge(k, i),
                ]
            )

        out.extend(np.sqrt(np.min(np.minimum(tri(a, b, d), tri(a, c, d)), axis=1)))
    return np.array(out)


def evaluate(ref, out):
    xyz = points(ref)
    rows = []
    for idx, point in enumerate(xyz):
        j = COLUMNS[idx % 8]
        src = out / str(idx)
        info = json.loads((src / "sheet.tifxyz" / "trace.json").read_text())
        cfg = info["camera"]
        if cfg["marks"] != [point[::-1]]:
            raise ValueError("Wrong simulated mark")
        frame = graph.Frame(cfg, 4)
        ids = np.where(abs(np.arange(ref.shape[1]) - j) <= 132)[0]
        u = ref[:, ids]
        d = np.linalg.norm(u - point, axis=-1)
        use = d <= 384
        small = (d <= 160) & (abs(ids - j) <= 60)
        v = u[use][:, ::-1]
        q = d[use]
        with np.load(src / "fit.npz", allow_pickle=False) as a:
            h, valid = a["height"], a["valid"]
            if hashlib.sha256(h.tobytes()).hexdigest() != info["digest"]:
                raise ValueError("Unexpected graph")
        control = np.load(src / "control.npy", allow_pickle=False)
        row = dict(
            index=idx,
            cut_columns=info["candidate_cut_columns"],
            ct=info["ct_sha256"],
            graph=info["digest"],
        )
        for k, r, keep in (
            ("tangent", np.zeros_like(h), np.ones_like(valid)),
            ("control", control, np.ones_like(valid)),
            ("proposal", h, valid),
        ):
            row[k] = measure(v, q, small[use], q > 192, frame, r, keep)
        rows.append(row)
    result = []
    for offset, expected in [(0, 152869), (8, 150808)]:
        group = rows[offset : offset + 8]
        numbers = {}
        for name in ("tangent", "control", "proposal"):
            numbers[name] = {
                g: {
                    k: sum(item[name][g][k] for item in group)
                    for k in ("hits", "depth_hits", "n", "bad", "missing")
                }
                for g in ("all", "near", "far")
            }
            if numbers[name]["all"]["n"] != expected:
                raise ValueError("Inclusion error")
        for root in ("all", "near", "far"):
            for other in ("tangent", "control"):
                numbers[root + "_wins_vs_" + other] = sum(
                    item["proposal"][root]["hits"] > item[other][root]["hits"] for item in group
                )
        result.append(numbers)
    if result[0]["tangent"]["near"]["n"] != 34505:
        raise ValueError("Check Loupe sample")
    return dict(groups=result, rows=rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    s = sub.add_parser("marks")
    s.add_argument("mesh", type=Path)
    s.add_argument("output", type=Path)
    s = sub.add_parser("trace")
    s.add_argument("points", type=Path)
    s.add_argument("output", type=Path)
    s.add_argument("cache", type=Path)
    s.add_argument("--fetch", action="store_true")
    s = sub.add_parser("score")
    s.add_argument("mesh", type=Path)
    s.add_argument("output", type=Path)
    a = parser.parse_args()
    if a.action == "marks":
        with a.output.open("x") as f:
            json.dump(points(reference(a.mesh)), f)
    elif a.action == "trace":
        run(QuarterScan(SCAN, a.cache, fetch=a.fetch), a.points, a.output)
    else:
        print(json.dumps(evaluate(reference(a.mesh), a.output), allow_nan=False))


if __name__ == "__main__":
    main()
