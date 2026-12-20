"""Spatial follow-up. Supply only detached landmarks and matching CT to prediction."""
import argparse
import json
from pathlib import Path
import tempfile
import time

import numpy as np

from scroll_layers._profiles import sample_stack, spacing
from scroll_layers._geometry import quadrilaterals
from scroll_layers.lattice import Lattice
from scroll_layers.scan import NativeScan
from scroll_layers.screen import accepted, observations
from scroll_layers.transport import _depth
from .fourth import SCANS, url
from .regions import ROOT, encode, sha
from .quality import Target
from .spatial import select


MARKS = "6307fb0cb8350515c8e328e7fd77a40b0ab56eb1254281ff5e8b238fba6143c7"
SITES = "3963155ffb653d01516b1df2feee3cc71e757aa71ae65b9d4c4cf5c78dba3074"
POLICIES = {"strict": 0, "compact": 2}


def read_marks(folder):
    raw = (folder/"marks.json").read_bytes()
    if sha(raw) != MARKS:
        raise ValueError("Unexpected landmark prompts")
    docs = json.loads(raw)
    if len(docs) != 24:
        raise ValueError("Unexpected number of regions")
    return docs


def sources():
    files = ("scroll_layers/_profiles.py", "scroll_layers/transport.py",
             "scroll_layers/_geometry.py", "scroll_layers/_offset.py", "scroll_layers/span.py",
             "scroll_layers/lattice.py", "scroll_layers/scan.py", "scroll_layers/volume.py",
             "scroll_layers/enclosure.cpp", "scroll_layers/screen.py", "bench/span_score.py",
             "regions/fourth.py", "regions/spatial.py", "regions/quality.py", "regions/transport.py")
    return {f: sha((ROOT.parent/f).read_bytes()) for f in files}


def _save(path, **arrays):
    path.parent.mkdir(exist_ok=True, parents=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as file:
        np.savez(file, **arrays)
        tmp = Path(file.name)
    if path.exists():
        raise FileExistsError(path)
    tmp.rename(path)


def _ident(data):
    return {k: sha(np.ascontiguousarray(v).tobytes()) for k, v in data.items()}


def _inputs(case, doc):
    s = case.split("-")[0]
    if doc["volume_url"] != url(s):
        raise ValueError("Unexpected acquisition")
    return Lattice(doc["rows"], doc["cols"], doc["xyz"]), SCANS[s][1]


def sample(case, doc, args):
    g, um = _inputs(case, doc)
    path = args.out/"stacks"/(case+".npz")
    if path.exists():
        with np.load(path, allow_pickle=False) as data:
            if str(data["sha256"]) != g.digest():
                raise ValueError("Changed landmarks")
        return
    scan = NativeScan(doc["volume_url"], args.cache, fetch=args.fetch)
    t = time.process_time()
    raw, prior, n, pin, step, info = sample_stack(scan, g, um)
    cpu = time.process_time()-t
    _save(path, raw=raw, prior=prior, n=n, pin=pin, step=step,
          windows=json.dumps(info), cpu=cpu, sha256=g.digest())


def _mask(scan, xyz, prior, pin):
    eligibility, faces, records = observations(scan, xyz, tuple(POLICIES.values()))
    masks = {k: accepted(xyz.astype(float), prior.astype(float), eligibility[c], faces, c, pin)
             for k, c in POLICIES.items()}
    return masks, records


def predict(case, doc, args):
    g, um = _inputs(case, doc)
    dest = args.out/"estimates"/(case+".npz")
    if dest.exists():
        read(case, doc, args.out)
        return
    scan = NativeScan(doc["volume_url"], args.cache, fetch=args.fetch)
    with np.load(args.out/"stacks"/(case+".npz"), allow_pickle=False) as data:
        raw, prior, n, pin = (data[key] for key in ("raw", "prior", "n", "pin"))
        step = int(data["step"])
        records = json.loads(str(data["windows"]))
        sampling_cpu = float(data["cpu"])
        if step != spacing(um) or str(data["sha256"]) != g.digest():
            raise ValueError("Profile acquisition or position mismatch")
    if not np.array_equal(prior[pin], g.xyz.reshape(-1, 3)):
        raise ValueError("Changed fixed coordinates")
    t = time.process_time()
    h, risk, gain = _depth(raw, prior, pin, step)
    xyz = (prior+h[..., None]*n).astype("<f4")
    prior = prior.astype("<f4")
    cpu = time.process_time()-t
    t = time.process_time()
    masks, checks = _mask(scan, xyz, prior, pin)
    check_cpu = time.process_time()-t
    t = time.process_time()
    base, controls = _mask(scan, prior, prior, pin)
    control_cpu = time.process_time()-t
    arrays = dict(xyz=xyz, prior=prior, pin=pin, risk=risk.astype("<f4"), **masks,
                  **{"spline_"+k: v for k, v in base.items()})
    info = dict(case=case, landmarks=g.digest(), hashes=_ident(arrays), sources=sources(),
                step=step, gain=gain, raw_sha256=sha(raw.tobytes()), sample_cpu=sampling_cpu,
                solve_cpu=cpu, screen_cpu=check_cpu, control_cpu=control_cpu,
                ct_digests=[sha(encode(group)) for group in (records, checks, controls)])
    _save(dest, **arrays, info=json.dumps(info, allow_nan=False))


def read(case, doc, out):
    g, um = _inputs(case, doc)
    with np.load(out/"estimates"/(case+".npz"), allow_pickle=False) as file:
        arrays = {k: file[k] for k in file.files if k != "info"}
        info = json.loads(str(file["info"]))
    if (info["sources"] != sources() or info["case"] != case or info["landmarks"] != g.digest()
            or info["hashes"] != _ident(arrays) or info["step"] != spacing(um)):
        raise ValueError("Different proposal or different algorithm")
    p, mask = arrays["xyz"], arrays["pin"]
    pins = np.zeros(g.shape, bool)
    pins[np.ix_(g.rows-g.rows[0], g.cols-g.cols[0])] = True
    if (not np.array_equal(mask, pins) or not np.isfinite(p).all()
            or not np.array_equal(p[pins], g.xyz.reshape(-1, 3).astype("<f4"))
            or not np.array_equal(arrays["prior"][pins], p[pins])):
        raise ValueError("Moved landmarks or invalid grid")
    return arrays, info


def measure(case, doc, truth, out):
    g, um = _inputs(case, doc)
    arrays, info = read(case, doc, out)
    prior = arrays["prior"]
    xyz = arrays["xyz"]
    pin = arrays["pin"]
    if not np.array_equal(truth[pin], g.xyz.reshape(-1, 3)):
        raise ValueError("Reference correspondence mismatch")
    target = Target(truth, doc["rows"], um)
    full = np.ones_like(pin)
    methods = {}
    methods["spline"], base = target.coverage(prior, full)
    methods["unchecked"], _ = target.coverage(xyz, full, base)
    for k in ("strict", "compact", "spline_strict", "spline_compact"):
        p = prior if k.startswith("spline_") else xyz
        rec, _ = target.coverage(p, arrays[k], base)
        if rec["irregular"] or rec["faces"] != int(quadrilaterals(arrays[k]).sum()):
            raise ValueError("Unexpected accepted cell count or shape")
        methods[k] = dict(rec, retained_landmarks=int((pin & arrays[k]).sum()))
    return dict(methods=methods, prediction={k: v for k, v in info.items() if k != "sources"})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("sample", "predict", "score"))
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--cache", type=Path, default=Path("cache"))
    parser.add_argument("--meshes", type=Path, default=Path("cache/mesh"))
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--cases", nargs="+")
    parser.add_argument("--seconds", type=int, help="finish the current region, then pause")
    args = parser.parse_args()
    docs = read_marks(args.out)
    if args.phase != "score":
        start = time.monotonic()
        for case in args.cases or sorted(docs):
            if args.seconds and time.monotonic()-start >= args.seconds:
                break
            operation = sample if args.phase == "sample" else predict
            operation(case, docs[case], args)
            print(args.phase, case, flush=True)
        return
    if args.cases or args.seconds:
        parser.error("Score the complete set of 24 regions")
    # Require all 24 outputs to be frozen and intact before loading the targets.
    for case, doc in docs.items():
        read(case, doc, args.out)
    sites, marks, references = select(args.meshes, args.fetch)
    if sites != json.loads((args.out/"sites.json").read_bytes()) or sha(encode(sites)) != SITES or marks != docs:
        raise ValueError("Different selection")
    cases = {k: measure(k, docs[k], references[k], args.out) for k in sorted(docs)}
    result = dict(marks=MARKS, sites=SITES, cases=cases, sources=sources())
    with (args.out/"transport.json").open("xb") as file:
        file.write(encode(result))
    print("Scored", len(cases), "regions")


if __name__ == "__main__":
    main()
