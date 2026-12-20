"""Detach a sparse lattice, reconstruct from CT, then evaluate separately."""
import argparse
import hashlib
import json
from pathlib import Path
import tempfile
import time

import numpy as np
from scipy import ndimage as ndi

from bench.review_score import review_score
from bench.span_predict import sha, sources
from bench.span_score import _geometry, _method
from scroll_layers._geometry import quadrilaterals
from scroll_layers.lattice import Lattice, lattice
from scroll_layers.volume import PublicScan
from .regions import ROOT


def revision():
    root = ROOT.parent
    files = ("scroll_layers/_patch.py", "scroll_layers/lattice.py", "regions/lattice.py")
    return {**sources(), **{file: sha(root/file) for file in files}}


def sparse(doc):
    cols = np.asarray(doc["cols"])
    keep = (cols-cols[0]) % 12 == 0
    if not keep[-1]:
        raise ValueError("This protocol requires a whole number of 12-cell intervals")
    g = Lattice(doc["rows"], cols[keep], np.asarray(doc["xyz"])[:, keep])
    return dict(**g.record(), volume_url=doc["volume_url"])


def select(study):
    if study == "third":
        from .third import load
        _, docs = load(ROOT/study)
    else:
        path = ROOT/study/("guides.json" if study == "first" else "curves.json")
        docs = json.loads(path.read_bytes())
    return {name: sparse(d) for name, d in docs.items()}


def load_inputs(folder, study):
    path = folder/(study+".json")
    data = json.loads(path.read_bytes())
    for name in data:
        if not (name.isascii() and name.replace("-", "").isalnum() and len(name) <= 64):
            raise ValueError("Invalid trial ID")
    return data


def digests(arrays):
    return {k: hashlib.sha256(np.ascontiguousarray(v)).hexdigest() for k, v in arrays.items()}


def read(folder, g, url):
    info = json.loads((folder/"measurements.json").read_bytes())
    path = folder/"grids.npz"
    if (info["sources"] != revision() or info["anchors_sha256"] != g.digest()
            or info["volume_url"] != url or info["sha256"] != sha(path)):
        raise ValueError("Different numerical revision, acquisition, landmarks or stored result")
    with np.load(path, allow_pickle=False) as data:
        arrays = dict(data)
    if digests(arrays) != info["array_sha256"]:
        raise ValueError("Array digest mismatch")
    return arrays, info


def predict(doc, cache, out, fetch):
    """Predict only from the detached sparse document and native CT."""
    g = Lattice(doc["rows"], doc["cols"], doc["xyz"])
    url = doc["volume_url"]
    if out.exists():
        return read(out, g, url)[1]
    scan = PublicScan(url, cache, fetch=fetch)
    arrays = {}

    def inspect(prior, full):
        arrays.update(spline=prior.astype("<f4"), unmasked=full.astype("<f4"))

    started = time.process_time()
    result = lattice(scan, g, inspect=inspect)
    seconds = time.process_time()-started
    arrays.update(solution=result.xyz.astype("<f4"), valid=result.valid, risk=result.risk.astype("<f4"))
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as temp:
        stage = Path(temp)/"case"
        stage.mkdir()
        path = stage/"grids.npz"
        np.savez(path, **arrays)
        info = dict(sources=revision(), anchors_sha256=g.digest(), volume_url=url,
                    array_sha256=digests(arrays), sha256=sha(path), windows=result.windows,
                    vertices=int(result.valid.sum()), faces=int(result.faces.sum()), cpu_seconds=seconds)
        (stage/"measurements.json").write_text(json.dumps(info, indent=2, allow_nan=False)+"\n")
        if result.faces.any():
            result.save(stage/"surface.tifxyz", metadata={"fit": "lattice", "level0_url": scan.base})
        if out.exists():
            raise FileExistsError(out)
        stage.rename(out)
    return info


def evaluate(truth, g, um, arr):
    rows, cols = g.rows-g.rows[0], g.cols-g.cols[0]
    idx = np.ix_(rows, cols)
    grid = arr["solution"]
    ok = arr["valid"]
    if not np.array_equal(g.xyz, truth[idx]) or not np.array_equal(
            grid[ok], arr["unmasked"][ok]) or np.any(grid[~ok] != -1.):
        raise ValueError("Reference, mask or geometry mismatch")
    if not np.array_equal(arr["unmasked"][idx], g.xyz.astype("<f4")):
        raise ValueError("Changed a measured position")
    full = np.ones(g.shape, dtype=bool)
    ref = _geometry([(0, truth, full)], rows, um)
    methods = {}
    for key in ("spline", "unmasked", "solution"):
        geo = _geometry([(0, arr[key], ok if key == "solution" else full)], rows, um)
        methods[key] = _method(ref, geo)
    review = review_score(arr, truth)
    if review["distant"] != methods["solution"]["distant"]:
        raise ArithmeticError("Review and coverage measurements disagree")
    labels, count = ndi.label(quadrilaterals(ok))
    return dict(anchors=g.xyz.size//3, target_vertices=truth.size//3, cells=len(ref[1]),
                anchors_kept=int(ok[idx].sum()), components=count,
                largest_component=int(np.bincount(labels.ravel())[1:].max(initial=0)),
                methods=methods, review=review)


def report(args, docs, root):
    from bench.guide_panels import inputs
    from scroll_layers.tifxyz import read_tifxyz
    if docs != select(args.study):
        raise ValueError("Unexpected detached landmarks")
    cases = {}
    for name, doc in docs.items():
        g = Lattice(doc["rows"], doc["cols"], doc["xyz"])
        url = doc["volume_url"]
        data, info = read(root/name, g, url)
        truth, _, original, um = inputs(args.study, name, args)
        if original != url:
            raise ValueError("Different acquisition")
        entry = evaluate(truth, g, um, data)
        if info["faces"] != entry["methods"]["solution"]["faces"]:
            raise ValueError("Inconsistent exported face count")
        if info["faces"]:
            grid, mask, _ = read_tifxyz(root/name/"surface.tifxyz")
            if not np.array_equal(grid, data["solution"]) or not np.array_equal(mask, data["valid"]):
                raise ValueError("Saved surface differs from evaluated result")
        entry.update(cpu_seconds=info["cpu_seconds"], volume_url=url, array_sha256=info["array_sha256"],
                     anchors_sha256=g.digest(), window_hashes=[w["ct_sha256"] for w in info["windows"]])
        cases[name] = entry
    summary = {}
    groups = sorted({c["volume_url"] for c in cases.values()})
    for method in ("spline", "unmasked", "solution"):
        line = {}
        for field in ("coverage", "reverse", "middle_coverage", "distant_rate"):
            per_group = []
            for group in groups:
                values = [c["methods"][method][field] for c in cases.values() if c["volume_url"] == group]
                available = [v for v in values if v is not None]
                if available:
                    per_group.append(np.mean(available))
            line[field] = float(np.mean(per_group)) if len(groups) == len(per_group) else None
        for field in ("hits", "distant", "matched", "faces", "irregular"):
            line[field] = sum(v["methods"][method][field] for v in cases.values())
        summary[method] = line
    return dict(study=args.study, cases=cases, equal_acquisition=summary, sources=revision())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("detach", "predict", "score"))
    parser.add_argument("--study", required=True, choices=("first", "second", "third"))
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--cache", type=Path, default=Path("cache"))
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--meshes", type=Path, help="public TIFXYZ cache when scoring")
    parser.add_argument("--cases", nargs="+", help="predict this subset only")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    root = args.out/args.study
    if args.cases and args.phase != "predict":
        parser.error("--cases is only available for prediction")
    if args.phase == "detach":
        data = select(args.study)
        with (args.out/(args.study+".json")).open("x", encoding="utf-8") as file:
            file.write(json.dumps(data, indent=2, allow_nan=False)+"\n")
        print(len(data), "detached grids")
        return
    docs = load_inputs(args.out, args.study)
    if args.phase == "predict":
        for name in args.cases or sorted(docs):
            info = predict(docs[name], args.cache, root/name, args.fetch)
            print(name, info["faces"], round(info["cpu_seconds"], 1), flush=True)
        return
    scores = report(args, docs, root)
    with (args.out/(args.study+"-scores.json")).open("x", encoding="utf-8") as file:
        file.write(json.dumps(scores, allow_nan=False, indent=2)+"\n")
    print(json.dumps(scores["equal_acquisition"], indent=2))


if __name__ == "__main__":
    main()
