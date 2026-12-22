# SPDX-License-Identifier: MIT
"""Search for readable sheets in a group of selected native CT boxes.
The search sees box origins and CT, optionally registered M7. No input point,
reference grid, ink label or access to the evaluator.
"""
from pathlib import Path
import argparse, json, time, hashlib
import numpy as np
from scipy import ndimage as ndi

from . import ink_phase as phase, ink_tie as tie, ink_slope as slope, ink_span as span
from . import ink_reread, read_one


OFFSETS = tuple(j for d in range(0, 61, 6) for j in ((-d, d) if d else (0,)))


def middle(obj):
    """Minimax balance of the integrated coordinate across requested boxes."""
    pts = obj.starts + 127.5
    probe = np.moveaxis(np.indices((11, 11, 11)), 0, -1).reshape(-1, 3) * 18.8 - 94
    u = obj.at(pts[:, None] + probe[None])
    return float((u.min(1).max() + u.max(1).min()) / 2)


def pivot(obj, level):
    """Center of a complete quad nearest to the centroid in the tangent plane."""
    grid = obj.mesh(level)
    ok = np.isfinite(grid).all(-1)
    iy, ix = np.where(ok[:-1, :-1] & ok[1:, :-1] & ok[1:, 1:] & ok[:-1, 1:])
    if not len(iy):
        raise ValueError("No complete quad at proposed level")
    loc = (grid[iy, ix].astype(float) + grid[iy + 1, ix + 1]) / 2
    pts = loc[obj.support(loc, rim=16) >= 0]
    if not len(pts):
        raise ValueError("No internal site with margin")
    center = obj.starts.mean(0) + 127.5
    d = (pts - center) @ obj.ax[:2].T
    return pts[[np.argmin(np.sum(d * d, 1))]]


def free_sheet(obj, first, dis):
    """Displace the grid without forcing it to run through a simulated mark."""
    yx = np.indices(first.shape[:2])
    delta = ndi.map_coordinates(dis, yx * 0.5, order=3, mode="nearest")
    sheet = first.astype(float) + obj.ax[2] * delta[..., None]
    live = np.isfinite(sheet).all(-1) & (obj.support(sheet) >= 0)
    h = (sheet - obj.center) @ obj.ax[2]
    for axis in (0, 1):
        a, b = [np.swapaxes(v, 0, axis) for v in (h, live)]
        jump = (abs(np.diff(a, axis=0)) > 6) & b[1:] & b[:-1]
        b[1:] &= ~jump
        b[:-1] &= ~jump
    sheet[~live] = np.nan
    sheet = (sheet + obj.base).astype("f4") - obj.base.astype("f4")
    sheet = span.only_component(sheet)
    if not np.isfinite(sheet).any():
        raise ValueError("No supported post-correction component")
    return sheet


def fit(obj, tensor, get, m7, level):
    marks = pivot(obj, level)
    first = slope.refine(obj, tie.solve(obj, marks), marks, tensor)[0]
    raw = phase.band(obj, first, get, m7)
    seed = tie.chart(obj, marks)[1] / 2
    if m7 is None:
        dis, meta = phase.contrast(raw, seed)
    else:
        graph = (first[::2, ::2].astype(float) - obj.center) @ obj.ax[2]
        dis, meta = phase.branch(raw, graph, seed)
    return free_sheet(obj, first, dis)


def coverage(obj, sheet, valid):
    p = ink_reread.lattice(sheet)[valid]
    counts = [int(np.count_nonzero((np.abs(p - (start + 127.5)) < 96).all(1))) for start in obj.starts]
    return counts, float(np.minimum(counts, 1024).mean() / 1024)


def contrast(prob, valid):
    """Band-pass energy in the interior, normalized against holes and edges."""
    inside = ndi.distance_transform_edt(np.pad(valid, 1))[1:-1, 1:-1] >= 12
    if not inside.any():
        return 0.0
    masked = np.where(valid, prob, 0.0).astype("f")
    mass = valid.astype("f")

    def smooth(k):
        a = ndi.gaussian_filter(masked, k, mode="constant")
        b = ndi.gaussian_filter(mass, k, mode="constant")
        return a[inside] / np.maximum(b[inside], 1.0e-10)

    return float(np.minimum((smooth(3) - smooth(24)) ** 2, 0.25).sum(dtype=float))


def build(obj, tensor, get, m7, model, root, offset):
    root = Path(root)
    root.mkdir(exist_ok=True, parents=True)
    if offset not in OFFSETS:
        raise ValueError("Unexpected search level")
    path = root / f"level-{offset}.npz"
    if path.exists():
        raise FileExistsError(path)
    t = time.monotonic()
    center = middle(obj)
    rec = dict(offset=int(offset), center=center, level=center + offset)
    try:
        sheet = fit(obj, tensor, get, m7, center + offset)
    except ValueError as exc:
        # Keep a geometric failure in the table. Stop for invalid input data.
        if any(s in str(exc) for s in ("M7", "registered", "CT block", "Check acquisition")):
            raise
        rec.update(failure=str(exc))
        arrays = {}
    else:
        block, ok = obj.cut(sheet, get)
        prob = read_one.read(block, ok, model)
        counts, boxes = coverage(obj, sheet, ok)
        energy = contrast(prob, ok)
        rec.update(
            boxes=boxes,
            contrast=energy,
            rank_score=energy * boxes**4,
            grid_sha256=hashlib.sha256(sheet.tobytes()).hexdigest(),
            score_sha256=hashlib.sha256(prob.tobytes()).hexdigest(),
            interior=counts,
            vertices=int(np.isfinite(sheet).all(-1).sum()),
            support=int(ok.sum()),
        )
        arrays = dict(sheet=sheet, valid=ok, prob=prob)
    rec.update(seconds=round(time.monotonic() - t, 3))
    tmp = path.with_suffix(".part")
    with tmp.open("wb") as f:
        np.savez(f, record=json.dumps(rec, allow_nan=False), **arrays)
    tmp.replace(path)
    return rec


def overlap(a, b):
    ca = np.isfinite(a).all(-1)
    cb = np.isfinite(b).all(-1)
    good = ca & cb
    return float(
        (np.linalg.norm(a[good] - b[good], axis=-1) <= 4).sum() / max(1, min(ca.sum(), cb.sum()))
    )


def lookup(root, d):
    with np.load(Path(root) / f"level-{d}.npz", allow_pickle=False) as f:
        return f["sheet"], f["valid"], f["prob"]


def select(root):
    records = []
    for d in OFFSETS:
        with np.load(Path(root) / f"level-{d}.npz", allow_pickle=False) as f:
            rec = json.loads(str(f["record"].item()))
        if rec["offset"] != d:
            raise ValueError("Check offsets")
        records.append(rec)
    usable = [v for v in records if "failure" not in v]
    if not usable:
        return dict(trials=records, order=[], shortlist=[], controls={})

    def ranking(key):
        # Python sorting preserves OFFSETS at ties.
        return [v["offset"] for v in sorted(usable, key=lambda x: -x[key])]

    order = ranking("rank_score")
    shortlist = []
    prior = []
    for d in order:
        sheet, _, _ = lookup(root, d)
        if any(overlap(sheet, s) > 0.5 for s in prior):
            continue
        prior.append(sheet)
        shortlist.append(d)
        if len(shortlist) == 3:
            break
    return dict(
        trials=records,
        order=order,
        shortlist=shortlist,
        controls=dict(
            central=usable[0]["offset"], boxes=ranking("boxes")[0], contrast=ranking("contrast")[0]
        ),
    )


def features(origins, get):
    obj = span.Span(origins, [span.tile(get(o)) for o in origins])
    tensor = slope.pack(obj, lambda i: slope.tensor(get(origins[i])))
    return obj, tensor


def report(root, obj, uid):
    import tifffile

    from .ink_choose import save_camera

    decision = select(root)
    save_camera(root, obj, uid)
    dest = root / "choices"
    dest.mkdir(exist_ok=False)
    for k, d in enumerate(decision["shortlist"], 1):
        sheet, valid, prob = lookup(root, d)
        span.export(dest / f"choice-{k}.tifxyz", sheet, obj.base, uid)
        tifffile.imwrite(dest / f"valid-{k}.tif", valid.astype("u1") * 255, metadata=None)
        tifffile.imwrite(dest / f"ink-{k}.tif", np.where(valid, prob, 0.0), metadata=None)
    (dest / "selection.json").write_text(json.dumps(decision, indent=2, allow_nan=False) + "\n")
    return decision


def main():
    from .ink_region import source
    from . import ink_setup
    import sys

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("scan", type=Path)
    p.add_argument("boxes", type=Path, help="JSON list of native Z,Y,X origins, each for a 256 cube")
    p.add_argument("out", type=Path)
    p.add_argument("--volume-id")
    p.add_argument("--m7", type=Path)
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--fetch-weights", action="store_true")
    p.add_argument("--threads", type=int, default=1)
    a = p.parse_args()
    if (
        a.threads < 1
        or a.out.exists()
        or any(a.out.resolve().is_relative_to(v.resolve()) for v in (a.scan, a.m7, a.cache) if v)
    ):
        p.error("Use positive threads and a new output directory outside inputs")
    ct = source(a.scan)
    origins = np.asarray(json.loads(a.boxes.read_bytes()))
    if origins.ndim != 2 or origins.shape[1] != 3 or origins.dtype.kind not in "iu" or not len(origins):
        p.error("Provide a nonempty JSON list of integer triples")
    if np.any(origins < 0) or np.any(origins > np.array(ct.shape) - 256):
        p.error("Boxes must fit inside the CT volume")

    def get(o):
        return np.asarray(ct[tuple(slice(k, k + 256) for k in o)])

    m7 = None
    if a.m7:
        field = source(a.m7)
        if field.shape != ct.shape:
            p.error("Check registration")
        m7 = phase.local_m7(field)
    src = a.cache / "villa-reader"
    if not a.fetch_weights and not all((src / k).is_file() for k in ink_setup.FILES):
        p.error("Use --fetch-weights to install reader sources")
    ink_setup.install(src)
    sys.path.insert(0, str(src.resolve()))
    model = read_one.load_reader("v3", a.cache, a.fetch_weights, a.threads)
    obj, tensor = features(origins, get)
    a.out.mkdir(parents=True, exist_ok=False)
    for offset in OFFSETS:
        rec = build(obj, tensor, get, m7, model, a.out, offset)
        print(offset, rec.get("rank_score", rec.get("failure")), flush=True)
    decision = report(a.out, obj, a.volume_id)
    print("Selected shifts", decision["shortlist"])


if __name__ == "__main__":
    main()
