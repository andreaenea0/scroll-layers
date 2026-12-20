"""Offline cross-check with pinned HF scoring functions and a Villa geometry stub.

This is not the complete original seed_surface scorer. No CT or inference.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import sys
import time
from types import ModuleType

for thread_env in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[thread_env] = "1"

import numpy as np
import snapshot


HERE = Path(__file__).resolve().parent
HF = "36262f70820155b196e5c2cd3468923011e34201"
VILLA = "d4f8ee852f85f1561df8d042e98b4c55fb60b316"
STARTS = "5ac00f39182f644804de366b96b86a1f362494d030dccb5899e82269e88338f4"
CONSENSUS = "vesuvius/src/vesuvius/neural_tracing/tracers/sheets/tracing/ct_accept/consensus.py"
PINS = {
    "consensus.py": "0c50a30e40dab265549907aee753dfa3a212847ef0e023325e4d3ac546e9cb74",
    "seed_surface_stub.py": "e11a80d146445e3c32005132cb3455f56cf53dae090b1996f69e763c735a0051",
    "front_seed.py": "eea29de598870a1bef4047b75cc82ef81e141440cdbddb0133b754552fa7d3db",
    "front_metric.py": "684290c6a4113998033359019b358b87df98ef4858520821194deb6d52729d28",
}
NOTE = ("HF front_metric and front_seed, unmodified. Missing seed_surface.render and "
        "seed_surface.retrace supplied by a partial interface to Villa PR 3024 consensus.py. "
        "This is a numerical cross-check, not the complete original scorer.")


def sha(blob):
    return hashlib.sha256(blob).hexdigest()


def encode(obj):
    return json.dumps(obj, sort_keys=True, allow_nan=False, separators=(",", ":")).encode()


def pinned(path, expected):
    data = path.read_bytes()
    if path.is_symlink() or sha(data) != expected:
        raise ValueError(f"SHA-256 mismatch at {path}")
    return data


def load_module(name, path, verified):
    module = ModuleType(name)
    module.__file__ = str(path)
    module.__package__ = name.rpartition(".")[0]
    sys.modules[name] = module
    exec(compile(verified, str(path), "exec"), module.__dict__)
    return module


def load_scorer():
    paths = {name: snapshot.SCORING/name for name in snapshot.SCORERS}
    paths["consensus.py"] = snapshot.SOURCES/CONSENSUS
    paths["seed_surface_stub.py"] = HERE/"seed_surface_stub.py"
    # Verify *all* source bytes before executing any of them. Compile precisely
    # those bytes, bypassing normal import lookup and bytecode caches.
    blobs = {k: pinned(paths[k], h) for k, h in PINS.items()}
    package = ModuleType("_bilinear_audit")
    package.__path__ = []
    sys.modules[package.__name__] = package
    for file in ("consensus.py", "seed_surface_stub.py", "front_seed.py", "front_metric.py"):
        stem = Path(file).stem
        module = load_module("_bilinear_audit."+stem, paths[file], blobs[file])
        setattr(package, stem, module)
        if file == "seed_surface_stub.py":
            module.install(package.consensus)
    return package


def compare(module, grid, site, xyz, valid):
    oriented = module.front_seed.orient(grid, site["heading"])
    metric = module.front_metric
    band = metric.reference(oriented, site)
    reference = metric.index(oriented, 2.)
    return metric.compare(reference, band, xyz, valid)


def inputs(path, ref, site, revision):
    if ref.is_symlink() or ref.stat().st_size > 2_201_024:
        raise ValueError(f"Unexpected reference file {ref}")
    grid = np.load(ref, allow_pickle=False)
    if (grid.ndim != 3 or grid.shape[-1] != 3 or grid.dtype != "<f4"
            or not grid.flags.c_contiguous or sha(grid) != site["grid_sha256"]):
        raise ValueError(f"Reference hash mismatch at {ref}")
    with np.load(path, allow_pickle=False) as data:
        xyz, ok, score = (data[k] for k in ("xyz", "valid", "disagreement"))
        limit = float(data["limit"])
        if (xyz.shape != (13, 37, 3) or ok.shape != (13, 37) or ok.dtype != np.bool_
                or score.shape != ok.shape or not np.isfinite(score).all()
                or not ok[0].all() or not (xyz[~ok] == -1.).all()
                or not np.array_equal(xyz[0, ::6], site["seed"]) or limit != 17.5):
            raise ValueError(f"Wrong lattice, seed or threshold at {path}")
        h = hashlib.sha256()
        for array, code in ((xyz, "<f8"), (ok, "u1"), (score, "<f8")):
            h.update(np.ascontiguousarray(array, dtype=code))
        if str(data["geometry"]) != h.hexdigest():
            raise ValueError(f"Prediction hash mismatch at {path}")
        if revision is not None:
            prompt = {k: np.asarray(site[k], float).tolist() for k in ("seed", "advance")}
            prompt["volume_url"] = site["volume_url"]
            identity = sha(encode(dict(prompt=prompt, source=revision, limit=limit)))
            if str(data["identity"]) != identity:
                raise ValueError(f"Prediction identity mismatch at {path}")
    return grid, xyz, ok, h.hexdigest()


def differences(rows, baseline):
    if rows.keys() != baseline.keys():
        raise ValueError("Different selections")
    detail = {}
    counts = dict.fromkeys(next(iter(rows.values())), 0)
    maxima = dict.fromkeys(counts, 0)
    for key, row in rows.items():
        if row.keys() != baseline[key].keys():
            raise ValueError(f"Different metric fields for {key}")
        for field, value in row.items():
            previous = baseline[key][field]
            if value != previous:
                counts[field] += 1
                maxima[field] = max(maxima[field], abs(value-previous))
                detail.setdefault(key, {})[field] = dict(adapted=value, original_run=previous)
    return dict(n=len(rows), exact_rows=len(rows)-len(detail), changed_by_field=counts,
                max_abs_difference=maxima, changed_values=detail)


def write(path, doc):
    blob = encode(doc)+b"\n"
    with path.open("xb") as f:
        f.write(blob)
    return sha(blob)


def main(argv=None):
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--cache", type=Path, required=True, help="Cache used by bench.run")
    cli.add_argument("--run", type=Path, required=True, help="Directory with predictions/ and candidate.json")
    cli.add_argument("--out", type=Path, required=True, help="New diagnostic directory")
    args = cli.parse_args(argv)
    print(NOTE, flush=True)
    predictions = args.run/"predictions"
    baseline = args.run/"candidate.json"
    starts = json.loads(pinned(args.cache/"starts.json", STARTS))["starts"]
    files = {f.stem: f for f in predictions.glob("*.npz")}
    if len(starts) != 439 or files.keys() != starts.keys():
        raise ValueError("Expected the complete set of 439 distinct predictions")
    revision = None
    experiment = args.run/"experiment.json"
    if experiment.exists():
        doc = json.loads(experiment.read_bytes())
        if doc["revision"] != sha(encode(doc["files"])) or doc["split"] != "evaluation":
            raise ValueError("Invalid experiment metadata")
        revision = doc["revision"]
    if any(args.out.resolve().is_relative_to(p.resolve()) for p in (args.run, args.cache)):
        raise ValueError("Use a diagnostic directory outside the input run and cache")
    if not baseline.is_file():
        raise FileNotFoundError("Run bench.run score before the mesh cross-check")
    args.out.mkdir(exist_ok=False, parents=True)
    os.environ["NUMBA_CACHE_DIR"] = str((args.out/"numba").resolve())
    import numba
    import scipy
    if numba.config.DISABLE_JIT:
        raise RuntimeError("Enable Numba for the full check")
    start = time.perf_counter()
    module = load_scorer()
    hashes, rows = {}, {}
    for i, key in enumerate(sorted(starts), 1):
        site = starts[key]
        grid, xyz, ok, hashes[key] = inputs(files[key], args.cache/"reference"/(key+".npy"), site, revision)
        rows[key], _ = compare(module, grid, site, xyz, ok)
        if i % 25 == 0 or i in (1, len(starts)):
            print(f"{i}/{len(starts)} in {time.perf_counter()-start:.1f}s", flush=True)
    result = dict(note=NOTE, hf_commit=HF, villa_commit=VILLA, starts_sha256=STARTS,
                  code_sha256={**PINS, "check_mesh.py": sha(Path(__file__).read_bytes())},
                  numpy=np.__version__, numba=numba.__version__, scipy=scipy.__version__,
                  n=len(rows), revision=revision, geometry_sha256=sha(encode(hashes)),
                  scores_sha256=write(args.out/"adapted.json", rows))
    data = baseline.read_bytes()
    diff = differences(rows, json.loads(data))
    result.update(comparison_sha256=write(args.out/"comparison.json", diff),
                  candidate_sha256=sha(data), exact_rows=diff["exact_rows"],
                  changed_by_field=diff["changed_by_field"], max_abs_difference=diff["max_abs_difference"])
    result["seconds"] = time.perf_counter()-start
    write(args.out/"run.json", result)
    print(json.dumps(result, indent=2, allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
