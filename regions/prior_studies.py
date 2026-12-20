"""Apply the transport draft to the earlier guide sets. These are development results."""
import argparse
import json
from pathlib import Path
import time

import numpy as np

from bench.guide_panels import inputs
from scroll_layers.cli import _spacing
from scroll_layers.lattice import Lattice
from scroll_layers.scan import NativeScan
from scroll_layers.transport import proposal
from .fourth import pinned, selection
from .lattice import sparse
from .quality import Target
from .regions import ROOT, encode, sha
from .transport import _ident, _mask, _save, sources


def prompts(group, layout, args):
    if group == "fourth":
        if args.fourth is None:
            raise ValueError("Supply the directory prepared by regions.fourth")
        return pinned(args.fourth/(layout+".json"), layout)
    docs = json.loads((ROOT/group/("guides.json" if group == "first" else "curves.json")).read_bytes())
    return docs if layout == "curves" else {k: sparse(d) for k, d in docs.items()}


def code():
    return dict(sources(), **{"regions/prior_studies.py": sha(Path(__file__).read_bytes())})


def predict(doc, args, dest):
    grid = Lattice(doc["rows"], doc["cols"], doc["xyz"])
    if dest.exists():
        return read(dest, grid, doc["volume_url"])[1]
    url = doc["volume_url"]
    um = _spacing(url, None)
    scan = NativeScan(url, args.cache, fetch=args.fetch)
    t = time.process_time()
    p, prior, risk, pin, windows = proposal(scan, grid, um)
    fit_cpu = time.process_time()-t
    t = time.process_time()
    masks, rec = _mask(scan, p, prior, pin)
    check_cpu = time.process_time()-t
    data = dict(xyz=p, prior=prior, fixed=pin, risk=risk, **masks)
    info = dict(sources=code(), marks=grid.digest(), inputs=int(pin.sum()), volume=url,
                arrays=_ident(data), ct=sha(encode([windows, rec])), voxel_um=um,
                gain=windows["gain"], fit_cpu=fit_cpu, check_cpu=check_cpu)
    _save(dest, **data, info=json.dumps(info, allow_nan=False))
    return info


def read(path, grid, url):
    with np.load(path, allow_pickle=False) as archive:
        arrays = {k: archive[k] for k in archive.files if k != "info"}
        info = json.loads(str(archive["info"]))
    pin = np.zeros(grid.shape, bool)
    pin[np.ix_(grid.rows-grid.rows[0], grid.cols-grid.cols[0])] = True
    if (info["sources"] != code() or info["volume"] != url or info["marks"] != grid.digest()
            or info["arrays"] != _ident(arrays) or not np.array_equal(pin, arrays["fixed"])
            or not np.array_equal(arrays["xyz"][pin], grid.xyz.reshape(-1, 3).astype("<f4"))):
        raise ValueError("Changed inputs or stored proposal")
    return arrays, info


def evaluate(doc, path, target, original, url, um):
    g = Lattice(doc["rows"], doc["cols"], doc["xyz"])
    data, info = read(path, g, url)
    if (not np.array_equal(target[data["fixed"]], g.xyz.reshape(-1, 3))
            or g.shape != target.shape[:2] or um != info["voxel_um"] or doc != original):
        raise ValueError("Acquisition or reference mismatch")
    metric = Target(target, g.rows-g.rows[0], um)
    full = np.ones_like(data["fixed"])
    methods = {}
    methods["spline"], base = metric.coverage(data["prior"], full)
    methods["unchecked"], _ = metric.coverage(data["xyz"], full, base)
    for name in ("strict", "compact"):
        methods[name], _ = metric.coverage(data["xyz"], data[name], base)
        if methods[name]["irregular"]:
            raise ValueError("Nonregular accepted faces")
    return dict(methods=methods, prediction={k: v for k, v in info.items() if k != "sources"})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("predict", "score"))
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--cache", type=Path, default=Path("cache"))
    parser.add_argument("--meshes", type=Path)
    parser.add_argument("--fourth", type=Path, required=True)
    parser.add_argument("--layout", choices=("sparse", "curves"), required=True)
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--seconds", type=int)
    args = parser.parse_args()
    base = args.out/args.layout
    start = time.monotonic()
    report = {}
    for group in ("first", "second", "third", "fourth"):
        docs = prompts(group, args.layout, args)
        if args.phase == "score" and group == "fourth":
            targets, dense, sparse_prompts = selection(args.fourth/"mesh", args.fetch)
        for k, doc in sorted(docs.items()):
            path = base/group/(k+".npz")
            if args.phase == "predict":
                if args.seconds and time.monotonic()-start >= args.seconds:
                    return
                meta = predict(doc, args, path)
                print(group, k, meta["inputs"], flush=True)
                continue
            if group == "fourth":
                target = targets[k]
                original = (sparse_prompts if args.layout == "sparse" else dense)[k]
                url = original["volume_url"]
                um = _spacing(url, None)
            else:
                target, guides, url, um = inputs(group, k, args)
                original = dict(**guides.record(), volume_url=url)
                if args.layout == "sparse":
                    original = sparse(original)
            if k in report:
                raise ValueError("Duplicate case")
            report[k] = dict(group=group, **evaluate(doc, path, target, original, url, um))
    if args.phase == "score":
        if len(report) != 32:
            raise ValueError("Missing regions")
        with (base/"scores.json").open("xb") as file:
            file.write(encode(dict(layout=args.layout, cases=report, sources=code())))
        print("Scored", len(report), "earlier regions")


if __name__ == "__main__":
    main()
