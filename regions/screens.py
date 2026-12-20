"""Verify CT support on frozen surfaces from the fourth set of public regions."""
import argparse
import hashlib
import json
from pathlib import Path
from tempfile import NamedTemporaryFile
import time
import numpy as np

from bench.span_predict import sha
from bench.span_score import read_prediction
from scroll_layers._geometry import quadrilaterals
from scroll_layers.lattice import Lattice
from scroll_layers.scan import NativeScan
from scroll_layers.screen import accepted, observations
from scroll_layers.span import Guides
from .fourth import HASH, SCANS, selection, pinned
from .lattice import read
from .quality import Target
from .regions import ROOT


def revision():
    return {f: sha(ROOT.parent/f) for f in (
        "regions/screens.py", "regions/quality.py", "regions/fourth.py", "scroll_layers/enclosure.cpp",
        "scroll_layers/screen.py", "scroll_layers/lattice.py", "scroll_layers/scan.py")}


def load(folder, doc, mode):
    cls = Lattice if mode == "lattice" else Guides
    g = cls(doc["rows"], doc["cols"], doc["xyz"])
    url = doc["volume_url"]
    if mode == "lattice":
        arrays, info = read(folder, g, url)
    else:
        arrays, info = read_prediction(folder, g, url)
        if info["fit"] != "register":
            raise ValueError("Wrong density control")
    pin = np.zeros(g.shape, bool)
    pin[np.ix_(g.rows, g.cols)] = True
    p = arrays["unmasked"]
    ok = arrays["valid"]
    if (not np.array_equal(p[ok], arrays["solution"][ok])
            or not np.array_equal(p[pin], g.xyz.reshape(-1, 3).astype("<f4"))):
        raise ValueError("Inconsistent mask or landmarks")
    return arrays, pin, info


def _digest(a):
    return hashlib.sha256(np.ascontiguousarray(a)).hexdigest()


def screen(arrays, pin, scan):
    p = arrays["unmasked"].astype(float)
    eligible, face_level, records = observations(scan, p, (0, 2))
    masks = {}
    for limit, method in ((0, "strict"), (2, "compact")):
        mask = accepted(p, arrays["spline"].astype(float), eligible[limit], face_level, limit, pin)
        if np.any(quadrilaterals(mask) & (face_level > limit)):
            raise ValueError("Candidate includes an unchecked face")
        masks[method] = mask
    return masks, dict(ct_sha256=[r["ct_sha256"] for r in records],
                       probes_by_level=np.bincount(face_level.ravel(), minlength=5).tolist())


def predict(case, doc, args):
    folder = args.out/args.layout/case
    arr, pin, info = load(folder, doc, args.layout)
    file = args.out/"screen"/args.layout/(case+".npz")
    if file.exists():
        return retrieve(file, info)[1]
    scan = NativeScan(doc["volume_url"], args.cache, fetch=args.fetch)
    start = time.process_time()
    masks, detail = screen(arr, pin, scan)
    rec = dict(revision=revision(), guards=detail, cpu_seconds=time.process_time()-start,
               input_sha256=info["array_sha256"], volume=doc["volume_url"], anchors=info["anchors_sha256"],
               results={name: _digest(mask) for name, mask in masks.items()})
    file.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=file.parent, delete=False) as tmp:
        np.savez(tmp, **masks, metadata=json.dumps(rec, allow_nan=False))
        path = Path(tmp.name)
    if file.exists():
        raise FileExistsError(file)
    path.rename(file)
    return rec


def retrieve(path, info):
    with np.load(path, allow_pickle=False) as results:
        rec = json.loads(str(results["metadata"]))
        masks = {mode: results[mode] for mode in ("strict", "compact")}
    if (rec["input_sha256"] != info["array_sha256"] or rec["revision"] != revision()
            or rec["volume"] != info.get("volume_url", info.get("volume"))
            or rec["anchors"] != info["anchors_sha256"]
            or rec["results"] != {name: _digest(mask) for name, mask in masks.items()}):
        raise ValueError("Incompatible prediction or CT screen")
    return masks, rec


def evaluate(case, doc, truth, args):
    folder = args.out/args.layout/case
    arr, pin, info = load(folder, doc, args.layout)
    masks, rec = retrieve(args.out/"screen"/args.layout/(case+".npz"), info)
    um = SCANS[case.split("-")[0]][1]
    if not np.array_equal(truth[pin], np.asarray(doc["xyz"]).reshape(-1, 3)):
        raise ValueError("Reference correspondence mismatch")
    metric = Target(truth, doc["rows"], um)
    measures = {}
    candidate = arr["unmasked"]
    measures["initial"], ref = metric.coverage(candidate, arr["valid"])
    measures["spline"], _ = metric.coverage(arr["spline"], np.ones_like(pin))
    measures["unchecked"], _ = metric.coverage(candidate, np.ones_like(pin))
    for mode, ok in masks.items():
        measures[mode], _ = metric.coverage(candidate, ok, ref)
        if measures[mode]["irregular"]:
            raise ValueError("Invalid proposal")
    return dict(methods=measures, evidence=rec, cpu_seconds=info["cpu_seconds"],
                ct_sha256=[w["ct_sha256"] for w in info["windows"]])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("predict", "score"))
    parser.add_argument("--layout", choices=("lattice", "register"), required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--cache", type=Path, default=Path("cache"))
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--cases", nargs="+")
    args = parser.parse_args()
    kind = "sparse" if args.layout == "lattice" else "curves"
    guides = pinned(args.out/(kind+".json"), kind)
    if args.phase == "predict":
        for key in args.cases or sorted(guides):
            result = predict(key, guides[key], args)
            print(key, result["results"]["compact"], flush=True)
        return
    if args.cases:
        parser.error("Score all twelve together")
    truth, _, _ = selection(args.out/"mesh", args.fetch)
    cases = {k: evaluate(k, guides[k], truth[k], args) for k in sorted(guides)}
    report = dict(layout=args.layout, inputs=HASH, cases=cases)
    with (args.out/"screen"/(args.layout+".json")).open("x", encoding="utf-8") as file:
        json.dump(report, file, indent=2, allow_nan=False)
        file.write("\n")
    for k, item in cases.items():
        print(k, {name: rec["hits"] for name, rec in item["methods"].items()})


if __name__ == "__main__":
    main()
