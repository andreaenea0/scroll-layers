"""Offline, single-session CPU replay of PR 3024 against a fixed prompt list.

The prediction loop sees seven-point prompts and CT only. Scoring reloads each
export and the corresponding verified reference after all predictions finish.
"""
from collections import defaultdict
import csv
import hashlib
import json
import os
from pathlib import Path
import platform
import resource
import sys
import time
from types import ModuleType

for _name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
              "NUMEXPR_NUM_THREADS", "NUMBA_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[_name] = "1"

import numpy as np
import snapshot

OFFICIAL = "5ac00f39182f644804de366b96b86a1f362494d030dccb5899e82269e88338f4"
PUBLISHED = "d3f6c4a7c00fb64618ce321648a4f075aea103d4d5ee9bc95203bf52db4ef991"
METHODS = ("villa", "refit", "accepted")
CLOCK = time.perf_counter


def encoded(obj):
    return json.dumps(obj, sort_keys=True, allow_nan=False, separators=(",", ":")).encode()


def digest(obj):
    return hashlib.sha256(encoded(obj)).hexdigest()


def write_json(path, obj):
    with path.open("xb") as f:
        f.write(encoded(obj) + b"\n")


def write_csv(path, rows):
    fields = dict.fromkeys(k for row in rows for k in row)
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(fields))
        writer.writeheader()
        writer.writerows(rows)


def unique(items):
    d = dict(items)
    if len(d) != len(items):
        raise ValueError("Duplicate JSON key")
    return d


def read_json(path, expected=None):
    raw = path.read_bytes()
    if expected is not None and hashlib.sha256(raw).hexdigest() != expected:
        raise ValueError(f"SHA-256 mismatch for {path}")
    return json.loads(raw, object_pairs_hook=unique)


def project_modules(root=snapshot.PROJECT):
    """Only CT and metric code is needed. Never run the candidate algorithm."""
    root = root.resolve(strict=True)
    if str(root) not in sys.path[:2]:
        sys.path.insert(1, str(root))
    import scroll_layers

    def unavailable(*args, **kwargs):
        raise RuntimeError("The candidate tracer must not run during a baseline comparison")

    # volume imports trace.validate, whose transitive imports expect the
    # extension even though none of the CT or scoring routines ever use it.
    name = "scroll_layers._kernels"
    if name not in sys.modules:
        stub = ModuleType(name)
        stub.chords = stub.profiles = stub.propagate = unavailable
        sys.modules[name] = scroll_layers._kernels = stub
    from scroll_layers import volume
    from bench import sources, metric, aggregate
    hashes = {}
    for package in ("bench", "scroll_layers"):
        for key, module in tuple(sys.modules.items()):
            if key == name or not (key == package or key.startswith(package + ".")):
                continue
            path = Path(module.__file__).resolve()
            if not path.is_relative_to(root / package):
                raise RuntimeError(f"Imported {key} outside the source checkout")
            hashes[str(path.relative_to(root))] = snapshot.sha(path)
    if sources.PROTOCOL_REVISION != snapshot.REV:
        raise ValueError("Benchmark and PR 3024 revisions differ")
    return volume.PublicScan, sources, metric.Reference, aggregate.evaluate, hashes


def select_ids(sites, *, explicit=None, per_scroll=None):
    """Preserve explicit order or interleave fixed hash rankings within scrolls."""
    if explicit is not None:
        if (not isinstance(explicit, list) or not explicit
                or not all(isinstance(k, str) and k in sites for k in explicit)
                or len(set(explicit)) != len(explicit)):
            raise ValueError("Expected distinct, known prompt IDs in a non-empty list")
        return list(explicit)
    if type(per_scroll) is not int or per_scroll < 1:
        raise ValueError("Specify a positive number of prompts per scroll")
    groups = defaultdict(list)
    for k in sites:
        groups[sites[k]["scroll"]].append(k)
    if not groups or min(map(len, groups.values())) < per_scroll:
        raise ValueError("Insufficient prompts for equal per-scroll selection")
    rank = lambda k: hashlib.sha256(("apollo-3024-v1/" + k).encode()).digest()
    ranked = [sorted(groups[s], key=rank) for s in sorted(groups)]
    return [g[i] for i in range(per_scroll) for g in ranked]


def memory():
    """Point-in-time RSS and cumulative process high-water mark, Linux KiB."""
    with open("/proc/self/status") as f:
        rss = next(int(s.split()[1]) for s in f if s.startswith("VmRSS:"))
    return dict(rss_kib=rss, peak_process_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


def checked(xyz, ok, points):
    xyz, ok = np.asarray(xyz, dtype="<f4"), np.asarray(ok)
    if (ok.ndim != 2 or not (1 <= len(ok) <= 13) or ok.shape[1] != 37
            or ok.dtype != np.bool_ or xyz.shape != (*ok.shape, 3) or not ok[0].all()
            or not np.isfinite(xyz[ok]).all() or (xyz[ok] < 0).any()
            or not np.allclose(xyz[0, ::6], points, rtol=0, atol=.01)):
        raise ValueError("Unexpected PR 3024 lattice or mismatched seed")
    return np.where(ok[..., None], xyz, np.float32(-1)), ok.copy()


def predict(pipe, inference, reader, points, advance, *, index, time_refit):
    order = list(METHODS if time_refit else ("villa", "accepted"))
    shift = index % len(order)
    order = order[shift:] + order[:shift]
    runs = []
    arrays = {}
    derived = None
    for name in order:
        before = reader.stats()
        start_rss = memory()["rss_kib"]
        wall, cpu = CLOCK(), time.process_time()
        if name == "villa":
            xyz, conf = pipe.baseline(reader, points, advance, threshold=.50, steps=12)
            ok = inference.connected_keep(conf, .50)
        else:
            result = pipe.extend(reader, points, advance, mode=name)
            xyz, ok = result.xyz, result.keep
        elapsed, process = CLOCK() - wall, time.process_time() - cpu
        delta = {k: v - before[k] for k, v in reader.stats().items()}
        record = dict(method=name, elapsed_s=elapsed, process_s=process,
                      outside_read_s=elapsed - delta["read_s"], start_rss_kib=start_rss,
                      **delta, **memory())
        runs.append(record)
        arrays[name + "_xyz"], arrays[name + "_ok"] = checked(xyz, ok, points)
        if name == "accepted":
            # The pinned pipeline returns refit.xyz before selecting its acceptance mask.
            derived = checked(result.xyz, result.refit_keep, points)
    if time_refit:
        if (not np.array_equal(derived[0], arrays["refit_xyz"])
                or not np.array_equal(derived[1], arrays["refit_ok"])):
            raise ValueError("Independent refit and accepted.refit_keep disagree")
    else:
        arrays["refit_xyz"], arrays["refit_ok"] = derived
    return arrays, runs


def cpu_only(out):
    for key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS',
                'NUMBA_NUM_THREADS', 'BLIS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
        os.environ[key] = '1'
    os.environ['NUMBA_CACHE_DIR'] = str((out / 'numba').resolve())
    os.environ['CUDA_VISIBLE_DEVICES'] = ''
    os.environ['HF_HUB_OFFLINE'] = '1'
    os.environ.pop('TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD', None)
    os.environ['TORCH_FORCE_WEIGHTS_ONLY_LOAD'] = '1'
    import torch
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    torch.manual_seed(0)
    return torch


def session(weights, folder):
    """Load verified CPU networks exactly once for this worker process."""
    t = CLOCK()
    report = dict(versions=snapshot.environment(), model_sha256=snapshot.verify_models(weights),
                  python=platform.python_version(), platform=platform.platform(), threads=1,
                  git=snapshot.GIT, auxiliary=snapshot.REV, base=snapshot.VILLA)
    torch = cpu_only(folder)
    import backend
    report["backend"] = backend.install(folder)
    from vesuvius.neural_tracing.tracers.sheets.tracing import inference
    from vesuvius.neural_tracing.tracers.sheets.tracing.ct_accept import CTAcceptPipeline
    unsafe = torch.serialization.get_unsafe_globals_in_checkpoint(weights / "last.pt")
    if unsafe:
        raise ValueError(f"Refused checkpoint globals {unsafe}")
    pipe = CTAcceptPipeline(str(weights / "last.pt"), str(weights), device="cpu", threshold=.92)
    cfg = pipe.cfg
    if (cfg.data.step, cfg.data.point_spacing, cfg.trace.spline_samples, cfg.data.volume_level) != (20., 60., 6, 0):
        raise ValueError("Unexpected Villa lattice")
    report.update(setup_s=CLOCK() - t, **memory())
    write_json(folder / "session.json", report)
    return pipe, inference


def score_one(path, info, prompt, site, cache, key, sources, Reference):
    if snapshot.sha(path) != info["grid_sha256"]:
        raise ValueError(f"Grid SHA-256 mismatch for {key}")
    grid = sources.reference(cache, key, site)
    sources._check_prompt(grid, site)
    reference = Reference(grid, site)
    results = {}
    with np.load(path, allow_pickle=False) as data:
        if str(data["prompt_sha256"]) != digest(prompt) or str(data["ct"]) != info["ct"]["sha256"]:
            raise ValueError(f"Input mismatch for {key}")
        for method in METHODS:
            xyz = data[method + "_xyz"]
            ok = data[method + "_ok"]
            clean, mask = checked(xyz, ok, prompt["seed"])
            if xyz.dtype != "<f4" or not np.array_equal(clean, xyz):
                raise ValueError(f"Corrupt exported lattice for {key}/{method}")
            results[method] = reference.score(clean, mask)
    return results


def published_deltas(path, scores, sites, evaluate, out):
    """Compare corresponding starts and arms only, preserving stopped cases."""
    table = read_json(path, PUBLISHED)["results"]
    subset = {k: {m: table[k][m] for m in METHODS} for k in scores}
    rows = []
    for key, result in scores.items():
        for method, row in result.items():
            delta = {field: value - subset[key][method][field] for field, value in row.items()}
            rows.append(dict(id=key, scroll=sites[key]["scroll"], method=method, **delta))
    write_csv(out / "delta_vs_published.csv", rows)
    write_json(out / "published_subset.json", evaluate(sites, subset))
    return {m: max(abs(r["coverage"]) for r in rows if r["method"] == m) for m in METHODS}
