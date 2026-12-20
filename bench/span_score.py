"""Evaluate sparse-curve continuations against separate public surface files."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from scroll_layers._geometry import quadrilaterals, regular_faces, sample
from scroll_layers.tifxyz import _area
from scroll_layers.span import Guides
from scroll_layers.volume import PublicScan, _assemble
from .metric import _faces, _normal, _Surface
from .span_predict import sha, sources


def registration(grid, scan):
    """Sample five fixed offsets around every reference cell center."""
    f = _faces(grid, *np.indices((len(grid)-1, grid.shape[1]-1)).reshape(2, -1))
    n = _normal(f, .5, .5)
    center = f.mean(axis=1)
    offsets = np.asarray([-40., -20., 0., 20., 40.])
    xyz = center[:, None]+offsets[None, :, None]*n[:, None]
    intensity = np.empty(xyz.shape[:2], dtype=float)
    used = set()
    for start in range(0, len(center), 384):
        q = xyz[start:start+384].reshape(-1, 3)
        if (q < 0.).any() or (q >= np.asarray(scan.shape[::-1])-1).any():
            raise ValueError("Registration sample outside scan")
        corners = np.asarray(list(np.ndindex(2, 2, 2)))
        ids = ((q[:, None, ::-1]+corners)//128).astype(int).reshape(-1, 3)
        keys = tuple(map(tuple, np.unique(ids, axis=0).tolist()))
        for key in keys:
            if key not in used:
                scan._ensure(key)
                used.add(key)
        win = _assemble(scan.shape, keys, scan._read)
        intensity[start:start+384] = sample(win.image, q-win.origin).reshape(-1, 5)
        del win
    mean = intensity.mean(0)
    fraction = float((intensity[:, 2] > 0).mean())
    contrast = float(mean[2]-mean[[0, 1, 3, 4]].mean())
    return dict(n=len(center), blocks=len(used), mean_intensity=mean.tolist(),
                center_fraction=fraction, contrast=contrast, weak=fraction < .95 or contrast <= 0.)


def _geometry(parts, rows, voxel_um):
    """Retain the complete cells of all parts, without repairing strip boundaries."""
    faces, interior = [], []
    bad = 0
    area = 0.
    for offset, raw, ok in parts:
        p = raw.astype(np.float64)
        if ok.shape != p.shape[:2] or p.shape != (*ok.shape, 3):
            raise ValueError("Grid does not match mask")
        if not np.isfinite(p).all():
            raise ValueError("Invalid XYZ")
        cell = quadrilaterals(ok)
        bad += int(np.sum(cell & ~regular_faces(p)))
        r, c = np.nonzero(cell)
        faces.append(_faces(p, r, c))
        gap = abs((offset+r+.5)[:, None]-rows[None]).min(axis=1)
        interior.append(gap > 2)
        area += _area(p, ok)*voxel_um**2/1e8
    q = np.concatenate(faces)
    return _Surface(q), _normal(q, .5, .5), np.concatenate(interior), bad, area


def _rate(success, count):
    return float(success/count) if count else None


def _measure(mesh, points, normals):
    # A degenerate baseline can have a very large bounding radius. Limit
    # the number of candidate face lists alive at the same time.
    if not len(points):
        return np.empty(0), np.empty(0)
    batch = 128 if mesh.size.max(initial=0.) > 100. else 2048
    results = [mesh.measure(points[i:i+batch], normals[i:i+batch])
               for i in range(0, len(points), batch)]
    return tuple(np.concatenate(parts) for parts in zip(*results))


def _method(reference, test):
    ref, normals, middle, _, _ = reference
    mesh, directions, inside, bad, area = test
    d, cosine = _measure(mesh, ref.tree.data, normals)
    e, view = _measure(ref, mesh.tree.data, directions)
    hit = (d <= 4.) & (cosine >= .8)
    rev = (e <= 4.) & (view >= .8)
    distant = e >= 8.
    return dict(faces=len(e), area_cm2=area, hits=int(hit.sum()), coverage=_rate(hit.sum(), len(hit)),
                middle_hits=int(hit[middle].sum()), middle_coverage=_rate(hit[middle].sum(), middle.sum()),
                matched=int(rev.sum()), reverse=_rate(rev.sum(), len(e)), distant=int(distant.sum()),
                distant_rate=_rate(distant.sum(), len(e)), irregular=bad,
                middle_faces=int(inside.sum()), middle_matched=int(rev[inside].sum()),
                middle_distant=int(distant[inside].sum()))


def read_prediction(folder, g, url):
    record = json.loads((folder/"measurements.json").read_bytes())
    path = folder/"grids.npz"
    if record.get("sources") != sources():
        raise ValueError("Prediction uses a different numerical revision")
    if (record["anchors_sha256"] != g.digest() or sha(path) != record["geometry_sha256"]
            or record["volume"] != url.rstrip("/").removesuffix("/0")+"/0"):
        raise ValueError("Mismatched geometry, anchors or acquisition")
    with np.load(path, allow_pickle=False) as data:
        raw = {k: data[k] for k in data.files}
    digest = {k: hashlib.sha256(np.ascontiguousarray(v)).hexdigest() for k, v in raw.items()}
    if record["array_sha256"] != digest:
        raise ValueError("Prediction arrays changed")
    return raw, record


def evaluate(target, g, arrays, voxel_um):
    if target.shape != (*g.shape, 3) or not np.isfinite(target).all() or target.min() <= 0:
        raise ValueError("Expected complete reference of matching dimensions")
    rows = g.rows-g.rows[0]
    cols = g.cols-g.cols[0]
    points = np.ix_(rows, cols)
    if not np.array_equal(target[points], g.xyz):
        raise ValueError("Reference and sparse observations disagree")
    valid = np.ones(g.shape, dtype=bool)
    main = arrays["solution"]
    mask = arrays["valid"]
    if (main.shape != target.shape or mask.shape != valid.shape or mask.dtype != valid.dtype
            or not (main[~mask] == -1.).all() or (main[mask] < 0.).any()
            or not np.isfinite(arrays["risk"]).all()
            or not np.array_equal(main[points][mask[points]], g.xyz.astype("<f4")[mask[points]])):
        raise ValueError("Broken mask, geometry or moved anchors")
    reference = _geometry([(0, target, valid)], rows, voxel_um)
    if reference[3]:
        raise ValueError("Irregular reference")
    report = dict(anchors=g.xyz.size//3, target_vertices=valid.size,
                  target_faces=len(reference[1]), target_area_cm2=reference[4],
                  middle_targets=int(reference[2].sum()))
    methods = {}
    for key in ("spline", "forward", "backward", "fused", "solution"):
        if key in ("forward", "backward"):
            parts = []
            for a, b in zip(rows, rows[1:]):
                q = arrays[f"{key}_{a}_{b}"]
                if q.shape != target[a:b+1].shape:
                    raise ValueError("Unexpected band dimensions")
                parts.append((a, q, valid[a:b+1]))
        else:
            if arrays[key].shape != target.shape:
                raise ValueError("Unexpected full grid dimensions")
            parts = [(0, arrays[key], mask if key == "solution" else valid)]
        methods[key] = _method(reference, _geometry(parts, rows, voxel_um))
    labels, count = ndi.label(quadrilaterals(mask))
    sizes = np.bincount(labels.ravel())[1:]
    report["solution_components"] = int(count)
    report["largest_component_faces"] = int(sizes.max(initial=0))
    report["methods"] = methods
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--selection", type=Path, required=True)
    parser.add_argument("--guides", type=Path, required=True)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--run", type=Path, required=True, help="directory from bench.span_predict")
    parser.add_argument("--fetch", action="store_true", help="permit public reference and CT downloads")
    parser.add_argument("--fit", choices=("full", "auto", "register", "none"), default="full")
    parser.add_argument("--json", type=Path, required=True)
    args = parser.parse_args()
    from regions.audit import target
    from regions.regions import ROOT
    spec = json.loads(args.selection.read_bytes())
    guide = json.loads(args.guides.read_bytes())
    catalog = ROOT/"sources.json"
    plan = json.loads((ROOT.parent/"evidence"/"span-plan.json").read_bytes())["selection"]
    if (sha(args.guides) != plan["guides_file_sha256"] or sha(catalog) != plan["sources_sha256"]
            or sha(args.selection) != plan["selection_file_sha256"]):
        raise ValueError("Unexpected source list, target selection or guide file")
    report = {}
    for name in plan["cases"]:
        case = spec["cases"][name]
        doc = guide[name]
        g = Guides(doc["rows"], doc["cols"], doc["xyz"])
        scan = PublicScan(doc["volume_url"], args.cache, fetch=args.fetch)
        grid = target(case, json.loads(catalog.read_bytes()), args.cache/"mesh", fetch=args.fetch)
        arrays, info = read_prediction(args.run/name, g, scan.base)
        if info.get("fit") != args.fit:
            raise ValueError("Mismatched correction setting")
        entry = evaluate(grid, g, arrays, case["voxel_um"])
        entry.update(registration=registration(grid, scan), measurement=info)
        report[name] = entry
        print(name, entry["methods"]["solution"], flush=True)
    with args.json.open("x", encoding="utf-8") as file:
        json.dump(report, file, indent=2, allow_nan=False)
        file.write("\n")


if __name__ == "__main__":
    main()
