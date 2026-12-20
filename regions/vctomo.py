"""Replay six paired guide experiments with December VCTomo reconstructions.

Prepare only extracts sparse positions from the matching public TIFXYZ.
Predict reads the detached guides and recorded CT. Score requires the two
reference frames and both sets of predictions.
"""
import argparse
import hashlib
import json
from pathlib import Path
import tempfile

import numpy as np

from bench.span_predict import run, sha, sources
from bench.span_score import evaluate, read_prediction
from scroll_layers.scan import NativeScan
from scroll_layers.span import Guides
from scroll_layers.tifxyz import read_tifxyz
from scroll_layers.volume import _request, _write
from .regions import ROOT, S3, FILES


PAIRS = {
    "PHerc0172": ("third", "20261206143101-7.910um-53keV-vctomo-pag80-masked.zarr", 7.91),
    "PHerc0306B": ("second", "20261202112005-8.640um-1.2m-116keV-vctomo-pag1000-masked.zarr", 8.64),
}
SITES = "a35c1b584134babc91c34c5f71a18dfd20cf3c3b1d387a7a968cc6921f8df218"
CURVES = "227d0de0cf633cd638b38110a41b3c6362721ddb27f7b502b1c99021b055bc61"


def content(path, expected):
    record = path.read_bytes()
    if hashlib.sha256(record).hexdigest() != expected:
        raise ValueError(f"Digest mismatch for {path.name}")
    return json.loads(record)


def target(name, site, cache, fetch):
    scroll = name.split("-")[0]
    group, vol, um = PAIRS[scroll]
    old = json.loads((ROOT/group/"curves.json").read_bytes())[name]
    if old["volume_url"] != site["original"]:
        raise ValueError("Unexpected prior volume")
    url = site["mesh"]
    if not url.startswith(S3+scroll+"/segments/") or not url.endswith("-on-"+vol.split("-")[0]+f"-{um:g}um.tifxyz"):
        raise ValueError("Expected registered VCTomo mesh")
    root = cache/scroll/url.split("/")[-1]
    for file in FILES:
        path = root/file
        limit = 512000 if file == "meta.json" else 10_000_000
        if not path.is_file() and not fetch:
            raise FileNotFoundError(f"Missing {path}. Pass --fetch to cache the reference.")
        if path.is_file() and path.stat().st_size > limit:
            raise ValueError("Oversized reference")
        data = path.read_bytes() if path.is_file() else _request(url+"/"+file, limit)
        if hashlib.sha256(data).hexdigest() != site["sha256"][file]:
            raise ValueError("Reference checksum mismatch")
        if not path.is_file():
            _write(path, data)
    xyz, ok, meta = read_tifxyz(root)
    i, j, side = site["row"], site["col"], int(np.sqrt(site["vertices"]))
    grid = xyz[i:i+side, j:j+side]
    if (not np.allclose(meta["scale"], [.05, .05]) or not ok[i:i+side, j:j+side].all()
            or grid.shape != (side, side, 3) or side*side != site["vertices"]
            or hashlib.sha256(np.ascontiguousarray(grid, dtype="<f4")).hexdigest() != site["new_grid"]):
        raise ValueError("Mismatched or masked crop")
    pts = grid[np.ix_(old["rows"], old["cols"])]
    g = Guides(old["rows"], old["cols"], pts)
    delta = np.linalg.norm(g.xyz-np.asarray(old["xyz"]), axis=2)
    if abs(delta.max()-site["max_input_change"]) > 1e-6:
        raise ValueError("Guide movement mismatch")
    return grid.astype(float), dict(**g.record(), volume_url=S3+scroll+"/volumes/"+vol+"/0")


def predict(doc, cache, out, fetch):
    g = Guides(doc["rows"], doc["cols"], doc["xyz"])
    scan = NativeScan(doc["volume_url"], cache, fetch=fetch)
    reader = sha(ROOT.parent/"scroll_layers/scan.py")
    if out.exists():
        _, info = read_prediction(out, g, scan.base)
        if info.get("fit") != "register" or info.get("scan_sha256") != reader:
            raise ValueError("Incompatible prediction or codec")
        return info
    arrays, result, timing = run(scan, g, fit="register")
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        stage = Path(tmp)/"trial"
        stage.mkdir()
        path = stage/"grids.npz"
        np.savez(path, **arrays)
        hashes = {k: hashlib.sha256(np.ascontiguousarray(v)).hexdigest() for k, v in arrays.items()}
        info = dict(fit="register", sources=sources(), anchors_sha256=g.digest(), volume=scan.base,
                    scan_sha256=reader, geometry_sha256=sha(path), array_sha256=hashes,
                    windows=result.windows, **timing)
        (stage/"measurements.json").write_text(json.dumps(info, indent=2, allow_nan=False)+"\n")
        if out.exists():
            raise FileExistsError(out)
        stage.rename(out)
    return info


def score(args, sites, docs):
    from bench.guide_panels import inputs
    from bench.review_score import review_score

    cases = {}
    for key, site in sites.items():
        group, _, um = PAIRS[key.split("-")[0]]
        args.meshes = getattr(args, group+"_meshes")
        ref, prompt, url, native_um = inputs(group, key, args)
        if native_um != um or url != site["original"]:
            raise ValueError("Original acquisition mismatch")
        truth, d = target(key, site, args.out/"mesh", args.fetch)
        if docs[key] != d or ref.shape != truth.shape:
            raise ValueError("Mismatched crops or new guides")
        g = Guides(d["rows"], d["cols"], d["xyz"])
        if not np.array_equal(g.rows, prompt.rows) or not np.array_equal(g.cols, prompt.cols):
            raise ValueError("Different landmark layouts")
        entry = dict(max_input_change=site["max_input_change"])
        for arm, path, target_grid, guides, volume in (
                ("original", getattr(args, group+"_predictions"), ref, prompt, url),
                ("vctomo", args.out/"register", truth, g, d["volume_url"])):
            arrays, info = read_prediction(path/key, guides, volume)
            if info.get("fit") != "register" or (arm == "vctomo"
                    and info.get("scan_sha256") != sha(ROOT.parent/"scroll_layers/scan.py")):
                raise ValueError("Changed fit or decoder")
            trial = evaluate(target_grid, guides, arrays, um)
            trial.update(volume=volume, anchors_sha256=guides.digest(), array_sha256=info["array_sha256"],
                         ct_sha256=[w["ct_sha256"] for w in info["windows"]], cpu_seconds=info["cpu_seconds"],
                         review=review_score(arrays, target_grid))
            if trial["review"]["distant"] != trial["methods"]["solution"]["distant"]:
                raise ValueError("Inconsistent distance counts")
            entry[arm] = trial
        cases[key] = entry
    return dict(sites_sha256=SITES, guides_sha256=CURVES, cases=cases)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("prepare", "predict", "score"))
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--cases", nargs="+", help="optionally restrict prediction")
    for group in ("second", "third"):
        parser.add_argument(f"--{group}-predictions", type=Path)
        parser.add_argument(f"--{group}-meshes", type=Path)
    args = parser.parse_args()
    file = args.out/"guides.json"
    if args.cases and args.action != "predict":
        parser.error("--cases only applies to predict")
    if args.action == "prepare":
        sites = content(ROOT/"vctomo-sites.json", SITES)
        docs = {k: target(k, rec, args.out/"mesh", args.fetch)[1] for k, rec in sites.items()}
        raw = (json.dumps(docs, allow_nan=False, indent=2)+"\n").encode()
        if hashlib.sha256(raw).hexdigest() != CURVES:
            raise ValueError("Unexpected detached guides")
        if not file.exists():
            _write(file, raw)
    docs = content(file, CURVES)
    if args.action == "predict":
        for key in args.cases or docs:
            info = predict(docs[key], args.cache, args.out/"register"/key, args.fetch)
            print(key, info["array_sha256"]["solution"], flush=True)
    elif args.action == "score":
        if not args.second_predictions or not args.third_predictions:
            parser.error("Pass --second-predictions and --third-predictions")
        report = score(args, content(ROOT/"vctomo-sites.json", SITES), docs)
        with (args.out/"score.json").open("x", encoding="utf-8") as f:
            json.dump(report, f, indent=2, allow_nan=False)
            f.write("\n")
        for key, rec in report["cases"].items():
            print(key, [rec[arm]["methods"]["solution"]["coverage"] for arm in ("original", "vctomo")])
    else:
        print(f"Verified {len(docs)} detached guide records")


if __name__ == "__main__":
    main()
