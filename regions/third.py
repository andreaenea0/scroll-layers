"""Replay a selection made before measuring the candidate on seven new areas.

The prediction program uses only the detached curves and native CT. This
module reads full TIFXYZ geometry to verify selection or evaluate predictions.
"""
import argparse
import json
from pathlib import Path
import re

import numpy as np

from bench.span_score import evaluate, read_prediction
from scroll_layers.span import Guides
from scroll_layers.tifxyz import read_tifxyz
from scroll_layers.volume import PublicScan, _request, _write
from .regions import ROOT, S3, FILES, geometry, inspect, options, sha, encode


VOLUME = {
    "PHerc0172": ("20241024131839", 7.910),
    "PHerc0343P": ("20250521134555", 8.640),
    "PHerc0500P2": ("20250820143440", 9.362),
}
_REGISTRATION = "9f50a7192dead5166ca6c3a12343b364cb3c003542d72a17044e6fdc58f475e7"
_CURVES = "282fe7175f62f11a13b68b22a6aec5757f6eae3f9efe46fd46fc172b10b6f2bc"


def load(folder):
    spec = (folder/"registration.json").read_bytes()
    curves = (folder/"curves.json").read_bytes()
    if sha(spec) != _REGISTRATION or sha(curves) != _CURVES:
        raise ValueError("Unexpected third study inputs")
    return json.loads(spec), json.loads(curves)


def source_grid(scroll, key, src, cache, fetch):
    volume, um = VOLUME[scroll]
    suffix = f"-on-{volume}-{um:g}um.tifxyz"
    if (not re.fullmatch(r"[0-9]+"+re.escape(suffix), key)
            or not re.fullmatch(re.escape(S3+scroll+"/segments/")+r"[A-Za-z0-9_-]+/mesh/"+re.escape(key),
                                src["url"])):
        raise ValueError("Unregistered TIFXYZ")
    folder = cache/scroll/key
    remaining = src["bytes"]
    for file in FILES:
        path = folder/file
        if not path.is_file() and not fetch:
            raise FileNotFoundError(f"Missing {path}. Add --fetch for the public download.")
        limit = min(remaining, 512000 if file == "meta.json" else 9000000)
        if path.is_file() and path.stat().st_size > limit:
            raise ValueError("Oversized reference")
        raw = path.read_bytes() if path.is_file() else _request(src["url"]+"/"+file, limit)
        if len(raw) > limit or sha(raw) != src["sha256"][file]:
            raise ValueError(f"{key}/{file} digest or size mismatch")
        if not path.is_file():
            _write(path, raw)
        remaining -= len(raw)
    xyz, _, doc = read_tifxyz(folder)
    if remaining or not np.allclose(doc["scale"], [.05, .05]):
        raise ValueError("Wrong length or pitch")
    return xyz.astype(float)


def select(scroll, spec, cache, fetch):
    """Replay the recorded public directory order and spacing constraints."""
    volume, um = VOLUME[scroll]
    links = spec["registered"]
    prefixes = [link.split("mesh/")[0] for link in links]
    order = sorted(prefixes, key=lambda x: sha(("final-guide-v1/"+x).encode()))
    if (prefixes != order or len(order) > 12 or len(set(order)) != len(order)
            or any("/raw/" in p for p in prefixes)):
        raise ValueError("Unexpected segment order")
    url = spec["volume_url"]
    if not url.startswith(f"{S3}{scroll}/volumes/{volume}-{um:.3f}um-"):
        raise ValueError("Wrong acquisition")
    chosen, targets, prompts = {}, {}, {}
    done, seen, used = set(), set(), []
    for cycle in range(4):
        before = len(chosen)
        for link in links:
            key = link.split("/")[-2]
            if key in done:
                continue
            src = spec["sources"][key]
            if src["url"] != S3+link[:-1] or "exclude" in src:
                raise ValueError("Registration mismatch")
            seen.add(key)
            xyz = source_grid(scroll, key, src, cache, fetch)
            surface = geometry(xyz, spec["shape"])
            found = False
            for side in (72, 60):
                pool = options(surface, side, um, "validation-"+scroll, key)
                for rank, (_, i, j) in enumerate(pool, 1):
                    hit = inspect(surface, i, j, side, um, used)
                    if hit is None:
                        continue
                    rec, grid = hit
                    lo, hi = np.asarray(rec["bbox_xyz"])
                    if any(not np.any((lo > b+320) | (a > hi+320)) for a, b in used):
                        continue
                    try:
                        g = Guides(list(range(0, side+1, 12)), list(range(0, side+1, 3)),
                                   grid[::12, ::3])
                    except ValueError:
                        continue
                    name = f"{scroll}-{1+len(chosen)}"
                    rec.update(source=key, volume_url=url, voxel_um=um, rank=rank, cycle=cycle)
                    chosen[name], targets[name] = rec, grid
                    prompts[name] = dict(**g.record(), volume_url=url)
                    used.append([lo, hi])
                    found = True
                    break
                if found:
                    break
            if not found:
                done.add(key)
            if len(chosen) >= 4:
                break
        if len(chosen) >= 4 or before == len(chosen):
            break
    if set(spec["sources"]) != seen or encode(chosen) != encode(spec["chosen"]):
        raise ValueError("Selection could not be replicated")
    return targets, prompts


def verify(spec, expected, meshes, fetch=False):
    if set(spec) != set(VOLUME):
        raise ValueError("Unknown accession")
    targets, guides = {}, {}
    for scroll, record in spec.items():
        patches, prompts = select(scroll, record, meshes, fetch)
        targets.update(patches)
        guides.update(prompts)
    if encode(guides) != encode(expected) or len(targets) != 7:
        raise ValueError("Detached guide mismatch")
    return targets


def score(spec, docs, targets, run):
    from bench.review_score import review_score

    reports = {}
    for key in sorted(targets):
        doc = docs[key]
        g = Guides(doc["rows"], doc["cols"], doc["xyz"])
        ref = targets[key]
        group = key.split("-")[0]
        record = spec[group]["chosen"][key]
        methods, fingerprints = {}, None
        entry = dict(anchors=g.xyz.size//3, target_vertices=ref.size//3,
                     cells=(g.shape[0]-1)*(g.shape[1]-1), area_cm2=record["area_cm2"],
                     methods=methods, cpu_seconds={}, reviews={}, components={})
        for mode in ("auto", "register"):
            arr, info = read_prediction(run/mode/key, g, doc["volume_url"])
            if info["fit"] != mode:
                raise ValueError(f"{key} fit mismatch")
            digests = [w["ct_sha256"] for w in info["windows"]]
            if fingerprints is not None and digests != fingerprints:
                raise ValueError(f"{key} CT mismatch")
            fingerprints = digests
            measured = evaluate(ref, g, arr, VOLUME[group][1])
            entry["components"][mode] = [measured["solution_components"], measured["largest_component_faces"]]
            stages = measured["methods"]
            for name in ("spline", "forward", "backward", "fused"):
                if methods.setdefault(name, stages[name]) != stages[name]:
                    raise ValueError(f"{key} changed common stage {name}")
            methods[mode] = stages["solution"]
            entry["cpu_seconds"][mode] = info["cpu_seconds"]
            entry["reviews"][mode] = review_score(arr, ref)
            if methods[mode]["distant"] != entry["reviews"][mode]["distant"]:
                raise ValueError("Review scoring and whole-grid scoring disagree")
            entry[mode+"_digest"] = info["array_sha256"]
        entry["window_hashes"] = fingerprints
        reports[key] = entry
    summary = {}
    for method in next(iter(reports.values()))["methods"]:
        data = {}
        for field in ("coverage", "reverse", "distant_rate", "middle_coverage"):
            means = []
            for group in VOLUME:
                group_values = [v["methods"][method][field] for k, v in reports.items()
                                if k.startswith(group+"-") and v["methods"][method][field] is not None]
                if group_values:
                    means.append(float(np.mean(group_values)))
            data[field] = float(np.mean(means)) if len(means) == len(VOLUME) else None
        for field in ("hits", "distant", "matched", "faces", "irregular"):
            data[field] = sum(v["methods"][method][field] for v in reports.values())
        summary[method] = data
    return dict(registration_sha256=_REGISTRATION, curves_sha256=_CURVES,
                equal_acquisition=summary, cases=reports)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--meshes", type=Path, required=True)
    parser.add_argument("--study", type=Path, default=ROOT/"third")
    parser.add_argument("--fetch", action="store_true", help="permit public reference downloads")
    parser.add_argument("--verify-only", action="store_true")
    parser.add_argument("--run", type=Path)
    parser.add_argument("--json", type=Path, help="new report file")
    args = parser.parse_args()
    if not args.verify_only and (not args.run or not args.json):
        parser.error("--run and --json required unless using --verify-only")
    spec, docs = load(args.study)
    targets = verify(spec, docs, args.meshes, args.fetch)
    print(f"Matched {len(targets)} surfaces to their detached input curves")
    if args.verify_only:
        return
    report = score(spec, docs, targets, args.run)
    with args.json.open("x", encoding="utf-8") as file:
        json.dump(report, file, indent=2, allow_nan=False)
        file.write("\n")
    print(json.dumps(report["equal_acquisition"], indent=2))


if __name__ == "__main__":
    main()
