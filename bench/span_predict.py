"""Run a sparse guide case without reading a reference mesh.

The output includes the full, masked Span along with four unmasked diagnostic
grids. The latter are required for an ablation study and must not be used as
accepted TIFXYZ geometry.
"""

import argparse
import hashlib
import json
from pathlib import Path
import tempfile
import time

import numpy as np

from scroll_layers.span import Guides, span
from scroll_layers.volume import PublicScan


def run(scan, g, *, fit="full"):
    saved = {}
    covered = np.zeros(g.shape[0]-1, bool)

    def capture(a, b, stages):
        if covered[a:b].any():
            raise ValueError("Overlapping reconstruction intervals")
        covered[a:b] = True
        for k, band in stages.items():
            # A one-way path can miss the far guide. Keep both endpoints
            # in each band and never connect across such a discrepancy.
            if k in ("forward", "backward"):
                saved[f"{k}_{a}_{b}"] = band.astype("<f4")
            else:
                if k not in saved:
                    saved[k] = np.full((*g.shape, 3), np.nan, dtype="<f4")
                saved[k][a:b+1] = band

    start = time.perf_counter()
    proc = time.process_time()
    result = span(scan, g, inspect=capture, fit=fit)
    timing = dict(elapsed_seconds=time.perf_counter()-start, cpu_seconds=time.process_time()-proc)
    if not covered.all() or not all(np.isfinite(v).all() for v in saved.values()):
        raise ArithmeticError("Incomplete diagnostic geometry")
    saved["unmasked"] = saved.pop("solution")
    saved["solution"] = result.xyz.astype("<f4")
    saved["valid"] = result.valid
    saved["risk"] = result.risk.astype("<f4")
    return saved, result, timing


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sources():
    """Identify the numerical implementation on both fresh and resumed runs."""
    from .run import ALGORITHM
    root = Path(__file__).resolve().parents[1]
    names = [f"scroll_layers/{k}" for k in (*ALGORITHM, "_bridge.py", "_registration.py", "review.py", "span.py")]
    return {f: sha(root/f) for f in [*names, "bench/span_predict.py"]}


def predict(g, url, cache, out, *, fetch=False, fit="full"):
    scan = PublicScan(url, cache, fetch=fetch)
    revision = sources()
    if out.exists():
        doc = json.loads((out/"measurements.json").read_bytes())
        if (doc["geometry_sha256"] != sha(out/"grids.npz") or doc["anchors_sha256"] != g.digest()
                or doc["volume"] != scan.base or doc.get("fit") != fit or doc.get("sources") != revision):
            raise ValueError("Found an incompatible or damaged output")
        return doc
    arrays, result, timing = run(scan, g, fit=fit)
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        stage = Path(tmp)/"trial"
        stage.mkdir()
        path = stage/"grids.npz"
        np.savez(path, **arrays)
        hashes = {k: hashlib.sha256(np.ascontiguousarray(v)).hexdigest() for k, v in arrays.items()}
        info = dict(fit=fit, sources=revision, anchors_sha256=g.digest(), volume=scan.base, geometry_sha256=sha(path),
                    array_sha256=hashes, windows=result.windows, **timing)
        (stage/"measurements.json").write_text(json.dumps(info, indent=2, allow_nan=False)+"\n")
        if out.exists():
            raise FileExistsError(out)
        stage.rename(out)
    return info


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--guides", type=Path, required=True, help="mapping of case name to curve JSON")
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True, help="new directory for each experiment")
    parser.add_argument("--fit", choices=("full", "auto", "register", "none"), default="full")
    parser.add_argument("--fetch", action="store_true", help="permit native CT downloads")
    args = parser.parse_args()
    cases = json.loads(args.guides.read_bytes())
    for name, doc in cases.items():
        if not (name.isascii() and name.replace("-", "").isalnum() and len(name) <= 64):
            raise ValueError("Expected an alphanumeric case name")
        g = Guides(doc["rows"], doc["cols"], doc["xyz"])
        info = predict(g, doc["volume_url"], args.cache, args.out/name, fetch=args.fetch, fit=args.fit)
        print(name, info["anchors_sha256"], info["array_sha256"]["solution"], flush=True)


if __name__ == "__main__":
    main()
