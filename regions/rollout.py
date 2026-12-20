"""Stress-test five successive CT predictions using only one initial rim.

This measures self-fed drift. It is not an unattended unwrapping command.
The output contains unmasked trial geometry for scoring, never a mesh to
add to a working segment.
"""
import argparse
import hashlib
import json
from pathlib import Path
import tempfile
import time

import numpy as np
from scipy import ndimage as ndi
from scipy.interpolate import CubicSpline

from bench.metric import _faces, _normal
from bench.span_predict import sha, sources
from bench.span_score import _geometry, _method
from scroll_layers._agreement import solve
from scroll_layers._geometry import (blur, connected, consistent_faces, export_grid, initial_line,
                                     orthogonal, quadrilaterals, unit)
from scroll_layers.fiber import _contrast, _risk
from scroll_layers.span import _touch
from scroll_layers.trace import _evidence, validate
from scroll_layers.volume import PublicScan
from .third import load, verify, VOLUME
from .regions import ROOT


def revision():
    root = ROOT.parent
    files = ("scroll_layers/fiber.py", "regions/rollout.py")
    return {**sources(), **{file: sha(root/file) for file in files}}


def _seam(grid, old):
    """Match the previous row exactly. Decay the shift over the next rows."""
    a = np.exp(-(np.arange(len(grid))/1.35)**2)
    result = grid+a[:, None, None]*(old-grid[0])
    result[0] = old
    return result


def _direction(grid, depth):
    x = grid[depth]
    tangent = unit(blur(np.gradient(x, axis=0), 1.4))
    delta = .75*(x-grid[depth-1])+.125*(x-grid[depth-2])
    return orthogonal(blur(unit(delta), 1.55), tangent)


def _trim(grid, ok):
    """Require local consistency and attachment through all earlier seams."""
    valid = ok & ~_touch(quadrilaterals(ok) & ~consistent_faces(grid))
    labels, count = ndi.label(quadrilaterals(valid))
    attached = np.zeros(count+1, bool)
    attached[labels[0]] = True
    attached[0] = False
    return _touch(attached[labels]) & valid


def straight(seed, advance):
    """Forty uniform pitches along the initial direction, as a geometry control."""
    line, v = initial_line(seed, advance)
    t = np.linspace(0, 90, 37)
    along = CubicSpline(np.arange(91), line, axis=0)(t)
    axis = unit(CubicSpline(np.arange(91), v, axis=0)(t))
    return along[None]+axis[None]*np.arange(41)[:, None, None]*20.


def grow(scan, seed, advance):
    """Only the first CT proposal sees externally supplied geometry."""
    p, v = validate(seed, advance)
    vertices = straight(p, v)[:1].astype("<f4").astype(float)
    allowed = np.ones((1, 37), bool)
    cautious = allowed.copy()
    signals = []
    reason = "complete"
    j = 8
    for k in range(5):
        try:
            validate(p, v)
        except ValueError:
            reason = "rim"
            break
        if np.any(p > np.asarray(scan.shape[::-1])-1):
            reason = "outside"
            break
        window = scan.window(p, v)
        origin = window.origin
        dense, score = solve(window.image, p-origin, v)
        grid = export_grid(dense)+origin
        grid[0, ::6] = p
        grid = _seam(grid, vertices[-1]).astype("<f4").astype(float)
        local = grid-origin
        has = _evidence(window.image, local)
        has &= ((grid >= 0.) & (grid <= np.asarray(scan.shape[::-1])-1)).all(-1)
        clipped = connected(grid, (score <= 17.5) & has) & has
        contrast = _contrast(window.image, local, clipped)
        risk = _risk(score, quadrilaterals(clipped), contrast)
        strict = clipped & (risk <= 9.)
        strict[0] = clipped[0]
        s = np.flatnonzero(clipped[j] & clipped[j-1])
        covered = 0 if not len(s) else int(s.max()-s.min())
        movement = np.linalg.norm(grid[j]-grid[0], axis=1)
        dirs = _direction(grid, j)
        regular = consistent_faces(grid)
        area = int(quadrilaterals(clipped[:j+1]).sum())
        signals.append(dict(degree=len(s), span=covered, unseen=int((~(has[j] & has[j-1])).sum()),
                            edge_score=float(np.median(score[j])), faces=area, ct=window.sha256,
                            blocks=len(window.blocks)))
        vertices = np.concatenate((vertices, grid[1:j+1]), axis=0)
        # Recheck both sides of each joint before accepting any crossing faces.
        allowed[-1] &= has[0]
        cautious[-1] &= has[0]
        allowed = _trim(vertices, np.concatenate((allowed, clipped[1:j+1])))
        cautious = _trim(vertices, allowed & np.concatenate((cautious, strict[1:j+1])))
        if k == 4:
            break
        if (allowed[-1, 4:-4].sum() < 6 or allowed[-2, 4:-4].sum() < 6
                or len(s) < 11 or covered < 10):
            reason = "insufficient"
            break
        if np.any(movement[6:-6] < j*13.) or np.any(movement[6:-6] > j*23.):
            reason = "fold"
            break
        if not regular[j-1].all() or not np.isfinite(dirs).all():
            reason = "irregular"
            break
        # Hidden proposals can guide the next CT solve but cannot be scored
        # as geometry or bridge a gap in either output mask.
        p, v = grid[j, ::6], dirs[::6]
        del window
    return vertices, allowed, cautious, signals, reason


def prompt(ref, url):
    c = (ref.shape[1]-1)//2-9
    pair = ref[3:5, c:c+19:3].astype(float)
    if pair.shape != (2, 7, 3):
        raise ValueError("Invalid starter")
    return dict(seed=pair[1].tolist(), advance=(pair[1]-pair[0]).tolist(), volume_url=url)


def predict(doc, cache, fetch):
    scan = PublicScan(doc["volume_url"], cache, fetch=fetch)
    p = np.asarray(doc["seed"])
    v = np.asarray(doc["advance"])
    t = time.process_time()
    baseline = straight(p, v)
    try:
        validate(p, v)
    except ValueError:
        geom = baseline[:2]
        ok = strict = np.zeros(geom.shape[:2], dtype=bool)
        records, reason = [], "invalid starter"
    else:
        geom, ok, strict, records, reason = grow(scan, p, v)
    return dict(result=geom.astype("<f4"), ok=ok, strict=strict, straight=baseline.astype("<f4"),
                records=json.dumps(records, allow_nan=False), reason=reason, cpu=time.process_time()-t)


def largest(mask):
    labels, _ = ndi.label(mask)
    return int(np.bincount(labels.ravel())[1:].max(initial=0))


def evaluate(ref, um, arr):
    c = (ref.shape[1]-1)//2-9
    corridor = ref[4:45, c:c+19].astype(float)
    rows = np.array([0])
    target = _geometry([(0, corridor, np.ones(corridor.shape[:2], bool))], rows, um)
    full = _geometry([(0, ref.astype(float), np.ones(ref.shape[:2], bool))], rows, um)
    methods = {}
    for name in ("straight", "ok", "strict"):
        if name == "straight":
            xyz = arr["straight"].astype(float)
            valid = np.ones(xyz.shape[:2], bool)
        else:
            xyz = arr["result"].astype(float)
            valid = arr[name]
        cells = quadrilaterals(valid)
        geom = _geometry([(0, xyz, valid)], rows, um)
        data = _method(target, geom)
        r, k = np.nonzero(cells)
        faces = _faces(xyz, r, k)
        wrong = np.zeros_like(cells)
        correct = np.zeros_like(cells)
        if len(faces):
            d, n = full[0].measure(faces.mean(1), _normal(faces, .5, .5))
            wrong[r, k] = d >= 8.
            correct[r, k] = (d <= 4.) & (n >= .8)
        steps = []
        for i in range(0, 40, 8):
            local = wrong[i:i+8]
            steps.append([int(a[i:i+8].sum()) for a in (cells, correct, wrong)]+[largest(local)])
        data.update(reverse_full=int(correct.sum()), distant_full=int(wrong.sum()),
                    worst_component=largest(wrong), steps=steps,
                    reached_last_row=bool(len(cells) == 40 and cells[-1].any()))
        methods[name] = data
    return dict(methods=methods, cpu=float(arr["cpu"]), records=json.loads(str(arr["records"])),
                reason=str(arr["reason"]))


def _digest(doc):
    return hashlib.sha256(json.dumps(doc, sort_keys=True, allow_nan=False).encode()).hexdigest()


def write_trial(out, case, cache, fetch):
    if out.exists():
        read_trial(out, case)
        return
    result = predict(case, cache, fetch)
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        stage = Path(tmp)/"trial"
        stage.mkdir()
        path = stage/"rollout.npz"
        np.savez(path, **result)
        record = dict(prompt_sha256=_digest(case), geometry_sha256=sha(path), sources=revision())
        (stage/"measurements.json").write_text(json.dumps(record, indent=2)+"\n")
        if out.exists():
            raise FileExistsError(out)
        stage.rename(out)


def read_trial(folder, case):
    path = folder/"rollout.npz"
    doc = json.loads((folder/"measurements.json").read_bytes())
    if (doc["geometry_sha256"] != sha(path) or doc["prompt_sha256"] != _digest(case)
            or doc["sources"] != revision()):
        raise ValueError("Incorrect rollout geometry, revision or prompt")
    with np.load(path, allow_pickle=False) as data:
        result = dict(data)
    if np.any(result["strict"] & ~result["ok"]):
        raise ValueError("Inconsistent rollout masks")
    return result, doc


def summary(cases):
    out = {}
    for name in ("straight", "ok", "strict"):
        data = {k: v["methods"][name] for k, v in cases.items()}
        coverages = [np.mean([row["coverage"] for key, row in data.items()
                              if key.startswith(g+"-")]) for g in VOLUME]
        cols = ("hits", "faces", "reverse_full", "distant_full", "irregular")
        total = {field: sum(row[field] for row in data.values()) for field in cols}
        total["equal_acquisition_coverage"] = float(np.mean(coverages))
        total["large_distant_component"] = sum(row["worst_component"] >= 9 for row in data.values())
        total["reached_row_40"] = sum(row["reached_last_row"] for row in data.values())
        total["reached_without_large_component"] = sum(row["reached_last_row"] and row["worst_component"] < 9
                                                        for row in data.values())
        out[name] = total
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("detach", "predict", "score"))
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--study", type=Path, default=ROOT/"third")
    parser.add_argument("--cache", type=Path, default=Path("cache"))
    parser.add_argument("--meshes", type=Path)
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    poses = args.out/"poses.json"
    if args.phase == "predict":
        for name, case in json.loads(poses.read_bytes()).items():
            if not (name.isascii() and name.replace("-", "").isalnum() and len(name) <= 64):
                raise ValueError("Invalid trial ID")
            write_trial(args.out/name, case, args.cache, args.fetch)
            print(name, flush=True)
        return
    if not args.meshes:
        parser.error("--meshes is required to detach or score")
    spec, docs = load(args.study)
    refs = verify(spec, docs, args.meshes, args.fetch)
    expected = {key: prompt(ref, docs[key]["volume_url"]) for key, ref in refs.items()}
    if args.phase == "detach":
        with poses.open("x", encoding="utf-8") as file:
            file.write(json.dumps(expected, indent=2, allow_nan=False)+"\n")
        print(len(expected), "detached two-row rims")
        return
    if expected != json.loads(poses.read_bytes()):
        raise ValueError("Rims disagree with the source")
    cases = {}
    for key, doc in expected.items():
        raw, info = read_trial(args.out/key, doc)
        rec = evaluate(refs[key], VOLUME[key.split("-")[0]][1], raw)
        rec["prompt_sha256"] = info["prompt_sha256"]
        rec["geometry_sha256"] = info["geometry_sha256"]
        cases[key] = rec
    report = dict(cases=cases, summary=summary(cases), sources=revision())
    with (args.out/"scores.json").open("x", encoding="utf-8") as file:
        file.write(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print(json.dumps(report["summary"], indent=2))


if __name__ == "__main__":
    main()
