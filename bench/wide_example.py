"""Reproduce the PHerc0211 sparse-curve study from verified public files."""
import argparse
import json
from pathlib import Path

import numpy as np

from edge_trial.replay import reference, read_grid, VOLUME, VOXEL
from scroll_layers.span import Guides, extract_guides
from scroll_layers.review import markers, rank
from scroll_layers.tifxyz import write_tifxyz
from .span_predict import predict
from .span_score import evaluate, read_prediction
from .review_score import review_score


CASES = {
    "211-5s": ([16, 30, 44, 57, 70], list(range(4, 296, 3))),
    "211-7d": ([16, 25, 34, 43, 52, 61, 70], list(range(4, 297, 2))),
    "211-7s": ([16, 25, 34, 43, 52, 61, 70], list(range(4, 296, 3))),
    "211-wide": ([58, 70], list(range(4, 296, 3))),
    "211-short": ([58, 70], list(range(124, 149, 3))),
}


def detach(cache, fetch, cases):
    mesh = reference(cache, fetch)
    return {key: dict(**extract_guides(mesh, *CASES[key]).record(), volume_url=VOLUME)
            for key in cases}


def reference_crop(mesh, key):
    rows, cols = CASES[key]
    xyz, ok = read_grid(mesh, (86, 300))
    sl = np.s_[rows[0]:rows[-1]+1, cols[0]:cols[-1]+1]
    if not ok[sl].all():
        raise ValueError("Incomplete target")
    return xyz[sl].astype(float)


def save(path, doc):
    with path.open("x", encoding="utf-8") as file:
        json.dump(doc, file, indent=2, allow_nan=False)
        file.write("\n")


def export(folder, guides):
    arrays, info = read_prediction(folder, guides, VOLUME)
    if info["fit"] != "register":
        raise ValueError("Unexpected fit")
    grid, valid = arrays["solution"], arrays["valid"]
    queue = rank(grid, valid, arrays["risk"])
    if queue:
        write_tifxyz(folder/"surface.tifxyz", grid, valid, pitch=(20., 20.), voxel_um=VOXEL,
                     metadata={"guides_sha256": guides.digest(), "acquisition": VOLUME})
        save(folder/"review.json", markers(queue))
    return arrays, info


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True, help="directory for the selected cases")
    parser.add_argument("--cache", type=Path, required=True, help="public CT and reference cache")
    parser.add_argument("--fetch", action="store_true", help="permit public reference and CT downloads")
    parser.add_argument("--case", choices=(*CASES, "all"), default="211-5s")
    parser.add_argument("--step", choices=("all", "prepare", "predict", "score"), default="all")
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    file = args.out/"guides.json"
    if args.step in ("all", "prepare"):
        names = CASES if args.case == "all" else [args.case]
        save(file, detach(args.cache, args.fetch, names))
    docs = json.loads(file.read_bytes())
    if not docs or set(docs)-set(CASES):
        raise ValueError("Unexpected case IDs")
    if args.step in ("all", "predict"):
        for key, rec in docs.items():
            guides = Guides(rec["rows"], rec["cols"], rec["xyz"])
            if rec["volume_url"] != VOLUME:
                raise ValueError("Unexpected acquisition")
            predict(guides, VOLUME, args.cache, args.out/key, fetch=args.fetch, fit="register")
    if args.step in ("all", "score"):
        if docs != detach(args.cache, args.fetch, docs):
            raise ValueError("Changed guides")
        mesh = reference(args.cache, args.fetch)
        report = {}
        for key, rec in docs.items():
            guides = Guides(rec["rows"], rec["cols"], rec["xyz"])
            arrays, info = export(args.out/key, guides)
            target = reference_crop(mesh, key)
            result = evaluate(target, guides, arrays, VOXEL)
            result["measurement"] = info
            report[key] = result
            print(key, result["methods"]["solution"], flush=True)
            save(args.out/key/"effort.json", review_score(arrays, target))
        save(args.out/"scores.json", report)


if __name__ == "__main__":
    main()
