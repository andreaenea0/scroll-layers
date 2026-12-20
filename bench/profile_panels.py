"""Show the largest gain, typical change and largest loss in the new fine cohort."""

import argparse
import csv
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.ndimage import map_coordinates

from bench.dense import erase
from bench.dense_cases import Corpus
from bench.dense_panels import view
from bench.profile_set import fine_plan
from scroll_layers.dense import interpolate
from scroll_layers.profile_match import propose


def choose(path):
    results = defaultdict(dict)
    with path.open() as f:
        for r in csv.DictReader(f):
            results[r["scan"], r["case"]][r["method"]] = float(r["rmse"])
    if len(results) != 356:
        raise ValueError("Expected the complete fine table")
    names = sorted(results)
    improvement = np.array([results[k]["plate"] - results[k]["flow"] for k in names])
    return [
        names[i]
        for i in [
            improvement.argmax(),
            abs(improvement - np.median(improvement)).argmin(),
            improvement.argmin(),
        ]
    ]


def panel(name, ref, ct, origin):
    def read(xyz):
        return map_coordinates(
            ct, (xyz - origin)[..., ::-1].transpose(2, 0, 1), order=1, output=np.float32
        )

    q, m = erase(ref, 63)
    trial = {"plate": interpolate(q, m), "joint": propose(q, m, read, source="ct2")}
    title = f"{name[0]}    /    63 x 63 gap    /    {name[1]}"
    return view(ct, origin, ref, m, trial, title)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("table", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    desk = Corpus(args.cache, fetch=args.fetch)
    picks = choose(args.table)
    plan = [e for e in fine_plan(desk) if (e["scroll"], e["hash"]) in picks]
    if len(plan) != 3:
        raise ValueError("Check input selection")
    args.output.mkdir(exist_ok=True, parents=True)
    for item, start, end, ref in desk.tiles(plan):
        name = (item["scroll"], item["hash"])
        image = panel(name, ref, desk.block(item["scan"], start, end), start)
        with (args.output / f"profile-fine-{picks.index(name) + 1}.png").open("xb") as f:
            image.save(f, "PNG", optimize=True)


if __name__ == "__main__":
    main()
