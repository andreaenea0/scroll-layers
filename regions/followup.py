"""Reproduce the geometry-only follow-up on five more scrolls.

The prediction program uses just curves.json and CT. This separate program
uses the original public surfaces to replay selection and score all arms.
"""

import argparse
import json
from pathlib import Path
import re

import numpy as np

from bench.span_score import evaluate, read_prediction, registration
from scroll_layers.span import Guides
from scroll_layers.tifxyz import read_tifxyz
from scroll_layers.volume import PublicScan, _request, _write
from .regions import ROOT, S3, FILES, geometry, inspect, options, sha, encode


MODES = ("auto", "full", "none")
VOLUME = {
    "PHerc0139": ("20250728140407", 9.362),
    "PHerc0306B": ("20250521133212", 8.640),
    "PHerc0343": ("20250521140437", 8.640),
    "PHerc0814": ("20250804134230", 9.362),
    "PHerc1447": ("20250521151220", 8.640),
}


def frozen(folder, plan):
    spec = (folder/"registration-plan.json").read_bytes()
    curves = (folder/"curves.json").read_bytes()
    if sha(spec) != plan["selection_file_sha256"] or sha(curves) != plan["guides_file_sha256"]:
        raise ValueError("Unexpected selection or sparse guides")
    study, inputs = json.loads(spec), json.loads(curves)
    if sorted(study) != sorted(VOLUME) or sorted(inputs) != sorted(plan["cases"]):
        raise ValueError("Unexpected cohort")
    if sorted(k for cfg in study.values() for k in cfg["chosen"]) != sorted(inputs):
        raise ValueError("Unpaired region and curve")
    return study, inputs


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


def replay_selection(scroll, spec, cache, fetch):
    """Use the fixed source-list snapshot. No intensity or prediction enters this function."""
    volume, um = VOLUME[scroll]
    prefixes = spec["prefixes"]
    order = sorted(prefixes, key=lambda p: sha(("span-85-surface/"+p).encode()))
    if (spec["ignored"] or prefixes != order or len(order) > 8 or len(set(order)) != len(order)
            or any("/raw/" in p for p in order)):
        raise ValueError("Unexpected directory order or raw source")
    by_prefix = {src["url"][len(S3):].split("mesh/")[0]: (key, src)
                 for key, src in spec["sources"].items()}
    if set(by_prefix) != set(order[:len(spec["sources"])]):
        raise ValueError("Source-list mismatch")
    used, chosen, targets, inputs = [], {}, {}, {}
    url, = {v["volume_url"] for v in spec["chosen"].values()}
    if not url.startswith(f"{S3}{scroll}/volumes/{volume}-{um:.3f}um-"):
        raise ValueError("Wrong acquisition")
    for p in order:
        if len(chosen) == 2:
            break
        key, src = by_prefix[p]
        xyz = source_grid(scroll, key, src, cache, fetch)
        surface = geometry(xyz, spec["shape"])
        for side in (72, 60):
            pool = options(surface, side, um, "adapt-"+scroll, key)
            for rank, (_, i, j) in enumerate(pool, 1):
                hit = inspect(surface, i, j, side, um, used)
                if hit is None:
                    continue
                desc, target = hit
                anchors = target[::12, ::3]
                gaps = [np.linalg.norm(np.diff(anchors, axis=ax), axis=-1)/spacing
                        for ax, spacing in enumerate((12, 3))]
                if any(np.any(dx < 4.) or np.any(dx > 34.) for dx in gaps):
                    continue
                g = Guides(list(range(0, side+1, 12)), list(range(0, side+1, 3)), anchors)
                name = f"{scroll}-{1+len(chosen)}"
                desc.update(source=key, volume_url=url, voxel_um=um, rank=rank)
                chosen[name] = desc
                used.append(np.asarray(desc["bbox_xyz"]))
                targets[name] = target.copy()
                inputs[name] = dict(g.record(), volume_url=url)
                if len(chosen) == 2:
                    break
            if len(chosen) == 2:
                break
    if encode(chosen) != encode(spec["chosen"]):
        raise ValueError(f"{scroll} crop or geometry changed")
    return targets, inputs


def verify(study, expected, cache, fetch):
    all_grids, all_inputs = {}, {}
    for scroll, spec in study.items():
        targets, inputs = replay_selection(scroll, spec, cache, fetch)
        all_grids.update(targets)
        all_inputs.update(inputs)
    if encode(all_inputs) != encode(expected):
        raise ValueError("Guides do not match resampled reference coordinates")
    return all_grids


def reduce_scores(cases):
    """Each scroll has equal weight after averaging its patches. Rates are fractions."""
    groups = {}
    for name in sorted(cases):
        groups.setdefault(name.split("-")[0], []).append(name)
    summary = {}
    for method in ("spline", *MODES):
        stats = summary[method] = {}
        for metric in ("coverage", "middle_coverage", "reverse", "distant_rate"):
            local = []
            for names in groups.values():
                values = [cases[n]["methods"][method][metric] for n in names]
                defined = [x for x in values if x is not None]
                if defined:
                    local.append(float(np.mean(defined)))
            stats[metric] = float(np.mean(local)) if len(local) == len(groups) else None
        stats["active_regions"] = sum(c["methods"][method]["faces"] > 0 for c in cases.values())
    diff = {f"auto_minus_{mode}": summary["auto"]["coverage"]-summary[mode]["coverage"]
            for mode in ("full", "none")}
    return dict(equal_scroll=summary, coverage_difference=diff)


def score(study, inputs, targets, run, cache, fetch):
    cases = {}
    for name, doc in inputs.items():
        scroll = name.split("-")[0]
        g = Guides(doc["rows"], doc["cols"], doc["xyz"])
        scan = PublicScan(doc["volume_url"], cache, fetch=fetch)
        if list(scan.shape) != study[scroll]["shape"]:
            raise ValueError("Unexpected source dimensions")
        target = targets[name]
        entry = dict(registration=registration(target, scan), methods={}, measurements={}, components={})
        for mode in MODES:
            arrays, info = read_prediction(run/mode/name, g, scan.base)
            if info.get("fit") != mode:
                raise ValueError(f"Unexpected correction in {name} {mode}")
            result = evaluate(target, g, arrays, VOLUME[scroll][1])
            entry["components"][mode] = [result.pop(k) for k in ("solution_components", "largest_component_faces")]
            stages = result.pop("methods")
            entry["methods"][mode] = stages.pop("solution")
            entry["measurements"][mode] = info
            if mode == MODES[0]:
                entry.update(result)
                entry["methods"].update(stages)
            elif (any(entry["methods"][k] != v for k, v in stages.items())
                  or any(entry[k] != v for k, v in result.items())):
                raise ValueError("Common stages or reference changed across methods")
        cases[name] = entry
        print(name, {k: entry["methods"][k]["hits"] for k in ("spline", *MODES)}, flush=True)
    return dict(cases=cases, **reduce_scores(cases))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True, help="CT cache, with a mesh subdirectory")
    parser.add_argument("--meshes", type=Path, help="alternative mesh cache")
    parser.add_argument("--fetch", action="store_true", help="permit public reference and CT downloads")
    parser.add_argument("--verify-only", action="store_true", help="only reproduce selection and curves")
    parser.add_argument("--run", type=Path, help="parent of the auto, full and none prediction directories")
    parser.add_argument("--json", type=Path, help="new file for the combined report")
    args = parser.parse_args()
    if not args.verify_only and (not args.run or not args.json):
        parser.error("--run and --json required unless using --verify-only")
    plan = json.loads((ROOT.parent/"evidence/auto-plan.json").read_bytes())["selection"]
    study, inputs = frozen(ROOT/"second", plan)
    targets = verify(study, inputs, args.meshes or args.cache/"mesh", args.fetch)
    print("Verified", len(targets), "reference crops and their sparse guides.", flush=True)
    if not args.verify_only:
        report = score(study, inputs, targets, args.run, args.cache, args.fetch)
        with args.json.open("x", encoding="utf-8") as file:
            json.dump(report, file, allow_nan=False, indent=2)
            file.write("\n")
        print(report["equal_scroll"], report["coverage_difference"])


if __name__ == "__main__":
    main()
