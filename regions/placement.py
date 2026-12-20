"""Evaluate placement error on the eight guided cases, without training or refitting."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from bench.span_predict import predict
from bench.span_score import read_prediction, _geometry, _method
from regions.followup import frozen, verify, VOLUME
from regions.regions import ROOT
from scroll_layers.span import Guides
from scroll_layers._geometry import unit


def perturb(g, name, arm):
    """Use only the supplied landmarks. Odd rows slip by one 20-voxel pitch."""
    down, right = np.gradient(g.xyz, g.rows, g.cols, axis=(0, 1))
    normal = unit(np.cross(down, right))
    shifts = np.ones(g.xyz.shape[:2])
    for r, c in np.ndindex(shifts.shape):
        token = f"jitter-v1/{name}/{r}/{c}".encode("ascii")
        shifts[r, c] = 2 if hashlib.sha256(token).digest()[-1] & 1 else -2
    p = g.xyz+shifts[..., None]*normal
    if arm == "slip":
        p[1::2] += 20.*unit(right[1::2])
    elif arm != "jitter":
        raise ValueError("Unknown placement error")
    return Guides(g.rows, g.cols, p)


def predict_all(arm, docs, cache, out, fetch, fit="auto"):
    failures = {}
    for name, doc in docs.items():
        g = Guides(doc["rows"], doc["cols"], doc["xyz"])
        try:
            noisy = perturb(g, name, arm)
        except ValueError as exc:
            failures[name] = str(exc)
            continue
        predict(noisy, doc["volume_url"], cache, out/arm/name, fetch=fetch, fit=fit)
    out.mkdir(exist_ok=True, parents=True)
    (out/(arm+"-rejected.json")).write_text(json.dumps(failures, sort_keys=True)+"\n")


def measure(docs, targets, out, original, fit="auto"):
    report = {}
    rejected = {arm: json.loads((out/(arm+"-rejected.json")).read_bytes()) for arm in ("jitter", "slip")}
    for name, doc in docs.items():
        g = Guides(doc["rows"], doc["cols"], doc["xyz"])
        actual = targets[name]
        scale = VOLUME[name.split("-")[0]][1]
        ok = np.ones(actual.shape[:2], dtype=bool)
        ref = _geometry([(0, actual, ok)], g.rows, scale)
        if not np.array_equal(actual[np.ix_(g.rows, g.cols)], g.xyz):
            raise ValueError("Unperturbed prompt differs from original reference")
        results = report[name] = {}
        for arm in ("clean", "jitter", "slip"):
            if name in rejected.get(arm, {}):
                results[arm] = {"rejected": rejected[arm][name]}
                continue
            prompt = g if arm == "clean" else perturb(g, name, arm)
            path = original/name if arm == "clean" else out/arm/name
            arrays, info = read_prediction(path, prompt, doc["volume_url"])
            if info.get("fit") != fit:
                raise ValueError("Unexpected fit type")
            info_out = results[arm] = dict(anchors=prompt.digest(),
                                           solution_sha256=info["array_sha256"]["solution"],
                                           ct=[x["ct_sha256"] for x in info["windows"]])
            for method in ("spline", "solution"):
                valid = ok if method == "spline" else arrays["valid"]
                test = _geometry([(0, arrays[method], valid)], g.rows, scale)
                info_out[method] = _method(ref, test)
    return dict(cases=report, rejected=rejected, equal_scroll=aggregate(report))


def aggregate(cases):
    scrolls = sorted({s.split("-")[0] for s in cases})
    summary = {}
    for arm in ("clean", "jitter", "slip"):
        methods = summary[arm] = {}
        for method in ("spline", "solution"):
            values = methods[method] = {}
            for metric in ("coverage", "middle_coverage", "reverse", "distant_rate"):
                by_scroll = []
                for scroll in scrolls:
                    local = []
                    for key, entry in cases.items():
                        if key.split("-")[0] != scroll:
                            continue
                        q = entry[arm].get(method)
                        if q is None and metric in ("coverage", "middle_coverage"):
                            local.append(0.)
                        elif q is not None and q[metric] is not None:
                            local.append(q[metric])
                    if local:
                        by_scroll.append(float(np.mean(local)))
                values[metric] = float(np.mean(by_scroll)) if len(by_scroll) == len(scrolls) else None
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fit", choices=("auto", "register"), default="auto")
    parser.add_argument("--phase", choices=("jitter", "slip", "score"), required=True)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--meshes", type=Path)
    parser.add_argument("--original", type=Path, help="directory with clean predictions of the same fit")
    parser.add_argument("--fetch", action="store_true", help="permit public CT or mesh downloads")
    args = parser.parse_args()
    plan = json.loads((ROOT.parent/"evidence/auto-plan.json").read_bytes())["selection"]
    spec, docs = frozen(ROOT/"second", plan)
    if args.phase != "score":
        predict_all(args.phase, docs, args.cache, args.out, args.fetch, args.fit)
        return
    if not args.original:
        parser.error("--original required for scoring")
    targets = verify(spec, docs, args.meshes or args.cache/"mesh", args.fetch)
    report = measure(docs, targets, args.out, args.original, args.fit)
    with (args.out/"scores.json").open("x", encoding="utf-8") as file:
        json.dump(report, file, indent=2, allow_nan=False)
        file.write("\n")


if __name__ == "__main__":
    main()
