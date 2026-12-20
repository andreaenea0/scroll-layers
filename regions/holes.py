"""Translate real gap footprints onto complete public meshes.

Preparation reads the original meshes. The fitting process operates only on
detached, masked arrays and native CT. Scoring reloads the references.
"""
import argparse
from functools import lru_cache
import hashlib
import json
from pathlib import Path
import time

import numpy as np
from scipy import ndimage as ndi

from scroll_layers._geometry import consistent_faces, dot, normal
from scroll_layers._patch import _BOX, _norm, fit_patch
from scroll_layers.holes import assess, _collisions
from scroll_layers.volume import PublicScan
from .third import load, verify, VOLUME
from .regions import ROOT


_FOOTPRINTS = "c29235aa1178343d9b9762883085ab7eb79f96339215ca5c81e5a51a84206b77"
_METHODS = ("bend", "ct2", "adaptive")
_LEVELS = ("strict", "standard", "wide")


def shapes():
    source = (ROOT/"footprints.json").read_bytes()
    if hashlib.sha256(source).hexdigest() != _FOOTPRINTS:
        raise ValueError("Unexpected gap footprints")
    out = {}
    for key, row in json.loads(source).items():
        bits = np.frombuffer(bytes.fromhex(row["bits"]), np.uint8)
        mask = np.unpackbits(bits, count=int(np.prod(row["shape"]))).reshape(row["shape"])
        if (row["count"] != mask.sum() or ndi.label(mask, structure=_BOX)[1] != 1
                or not mask[[0, -1]].any(1).all() or not mask[:, [0, -1]].any(0).all()):
            raise ValueError("Inconsistent footprint")
        out[key] = mask.astype(bool)
    if len(out) != 50 or sum(m.sum() for m in out.values()) != 3631:
        raise ValueError("Unexpected footprint count")
    return out


def cut(name, key, grid, mask):
    """One deterministic translation per source and shape, no CT-based selection."""
    available = np.array(grid.shape[:2])-np.array(mask.shape)-8
    if np.min(available) < 0:
        raise ValueError("Surface too small")
    h = hashlib.sha256(("hole-shape-v1/"+name+"/"+key).encode()).hexdigest()
    a, b = np.array([int(h[:8], 16), int(h[8:16], 16)]) % (available+1)+4
    x, y = mask.shape
    sl = (slice(int(a-2), int(a+x+2)), slice(int(b-2), int(b+y+2)))
    local = grid[sl].astype(float)
    hole = np.pad(mask, 2)
    local[hole] = -1.
    return sl, local, hole


def _digest(grid, hole):
    source = np.ascontiguousarray(grid, dtype="<f8").tobytes()+hole.tobytes()
    return hashlib.sha256(source).hexdigest()


def prepare(root, docs, targets):
    root.mkdir(exist_ok=True, parents=True)
    for name in sorted(targets):
        for key, mask in shapes().items():
            _, grid, hole = cut(name, key, targets[name], mask)
            file = root/(name+"--"+key+".npz")
            with file.open("xb") as f:
                np.savez_compressed(f, grid=grid, hole=hole, url=docs[name]["volume_url"])


def _cached_scan(url, cache, fetch):
    scan = PublicScan(url, cache, fetch=fetch, workers=4)
    raw = scan._read

    @lru_cache(maxsize=64)
    def read(key, stop):
        return raw(key, tuple(slice(0, int(n)) for n in stop))

    scan._read = lambda key, sl: read(key, tuple(s.stop-s.start for s in sl))
    return scan


def predict(source, dest, cache, fetch, cases):
    dest.mkdir(exist_ok=True, parents=True)
    selected = 0
    scan, url = None, None
    for file in sorted(source.glob("*.npz")):
        name, key = file.stem.split("--")
        if cases and name not in cases:
            continue
        selected += 1
        output = dest/file.name
        if output.is_file():
            continue
        with np.load(file, allow_pickle=False) as data:
            grid, hole, link = data["grid"], data["hole"], str(data["url"])
        if not (grid[hole] == -1.).all():
            raise ValueError("Masked values were not detached")
        if link != url:
            scan, url = _cached_scan(link, cache, fetch), link
        start = time.process_time()
        solutions, supported, info = fit_patch(scan, grid, hole)
        info.update(cpu_seconds=time.process_time()-start,
                    input_sha256=_digest(grid, hole), url=link)
        if not all(np.array_equal(g[~hole], grid[~hole]) for g in solutions.values()):
            raise ArithmeticError("Known vertex changed")
        subset = {k: g[hole].astype(np.float32) for k, g in solutions.items()}
        temp = output.with_suffix(".partial")
        with temp.open("wb") as stream:
            np.savez_compressed(stream, **subset, support=supported,
                                info=json.dumps(info, allow_nan=False))
        temp.replace(output)
    if not selected:
        raise FileNotFoundError("No matching detached masks")


def measure(truth, fitted, mask):
    delta = (fitted-truth)[mask]
    e = _norm(delta)
    distance = abs(dot(delta, normal(truth, .67)[mask]))
    return dict(count=len(e), correct=int((e <= 4.).sum()), maximum=float(e.max()),
                normal=float(np.median(distance)), distant=int((e >= 8.).sum()),
                irregular=int((~consistent_faces(fitted)).sum()))


def _screen(ref, sl, grid, hole, support, info):
    results = {level: assess(grid, hole, support, info, level)["status"] for level in _LEVELS}
    if "proposed" in results.values():
        whole = ref.copy()
        whole[sl][hole] = grid[hole]
        record = {"status": "proposed"}
        _collisions(whole, np.ones(whole.shape[:2], bool), [(sl, hole, record)], 5.)
        for k, value in list(results.items()):
            if value == "proposed":
                results[k] = record["status"]
    return results


def score_one(root, name, key, ref, mask, url):
    sl, original, hole = cut(name, key, ref, mask)
    with np.load(root/(name+"--"+key+".npz"), allow_pickle=False) as data:
        info = json.loads(str(data["info"]))
        if info["input_sha256"] != _digest(original, hole) or info["url"] != url:
            raise ValueError("Input or acquisition mismatch")
        rec = dict(window=info["ct_sha256"], seconds=info["cpu_seconds"],
                   position=[s.start+2 for s in sl], scores={})
        for method in _METHODS:
            grid = original.copy()
            answer = data[method]
            if (answer.shape != grid[hole].shape or not np.isfinite(answer).all()
                    or answer.dtype != np.float32):
                raise ValueError("Invalid prediction")
            grid[hole] = answer
            rec["scores"][method] = measure(ref[sl], grid, hole)
            if method == "adaptive":
                rec["screen"] = _screen(ref, sl, grid, hole, data["support"], info)
    return rec


def aggregate(rows):
    out = {}
    for method in _METHODS+_LEVELS:
        values = [r["scores"][method if method in _METHODS else "adaptive"] for r in rows
                  if method in _METHODS or r["screen"][method] == "proposed"]
        part = out[method] = {k: sum(v[k] for v in values)
                              for k in ("count", "correct", "distant", "irregular")}
        part.update(n=len(values), complete=sum(v["maximum"] <= 4. for v in values),
                    any_distant=sum(v["distant"] > 0 for v in values),
                    median_normal=float(np.median([v["normal"] for v in values])) if values else None)
    return out


def score(root, docs, targets):
    rows = {name: {key: score_one(root, name, key, ref, mask, docs[name]["volume_url"])
                   for key, mask in shapes().items()} for name, ref in sorted(targets.items())}
    by_case = {k: aggregate(list(v.values())) for k, v in rows.items()}
    pooled = aggregate([v for group in rows.values() for v in group.values()])
    average = {}
    for method in _METHODS+_LEVELS:
        items = []
        for source in VOLUME:
            values = [v for k, v in by_case.items() if k.startswith(source+"-")]
            items.append(np.mean([[v[method][f]/v["bend"]["count"]
                                   for f in ("correct", "distant", "count")] for v in values], axis=0))
        average[method] = dict(zip(("correct", "distant", "predicted"), np.mean(items, axis=0)))
    return dict(footprints_sha256=_FOOTPRINTS, pooled=pooled, equal_acquisition=average,
                by_area=by_case, measurements=rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("step", choices=("prepare", "predict", "score"))
    parser.add_argument("--out", type=Path, required=True, help="directory for this experiment")
    parser.add_argument("--cache", type=Path, help="CT cache for predict")
    parser.add_argument("--meshes", type=Path, help="reference cache for prepare and score")
    parser.add_argument("--study", type=Path, default=ROOT/"third")
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--cases", nargs="+", help="optional subset for a prediction batch")
    args = parser.parse_args()
    inputs = args.out/"inputs"
    dest = args.out/"predictions"
    if args.step == "predict":
        if not args.cache:
            parser.error("--cache required")
        predict(inputs, dest, args.cache, args.fetch, args.cases)
        return
    if not args.meshes or args.cases:
        parser.error("--meshes required, --cases only allowed for predict")
    spec, docs = load(args.study)
    refs = verify(spec, docs, args.meshes, args.fetch)
    if args.step == "prepare":
        prepare(inputs, docs, refs)
    else:
        report = score(dest, docs, refs)
        with (args.out/"scores.json").open("x", encoding="utf-8") as file:
            json.dump(report, file, allow_nan=False, separators=(",", ":"))
            file.write("\n")
        print(json.dumps(report["pooled"], indent=2))


if __name__ == "__main__":
    main()
