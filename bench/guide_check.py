"""Independently verify the 13 development regions and PHerc0211 guide study."""
import argparse
import json
from pathlib import Path

from regions.regions import ROOT
from .guide_panels import inputs
from .review_score import review_score
from .span_score import evaluate, read_prediction


def compare(got, expected, key):
    if isinstance(expected, dict):
        if got.keys() != expected.keys():
            raise ValueError(f"{key} keys differ")
        for k, v in expected.items():
            compare(got[k], v, key+"/"+k)
    elif isinstance(expected, float):
        if not abs(got-expected) <= 1.e-10:
            raise ValueError(f"{key} disagrees with the stored measurement")
    elif got != expected:
        raise ValueError(f"{key} disagrees with the stored value")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", required=True, choices=("first", "second", "wide"))
    parser.add_argument("--run", type=Path, required=True, help="directory with cases made by span_predict")
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--meshes", type=Path, help="reference cache, default CACHE/mesh")
    parser.add_argument("--fetch", action="store_true", help="permit public reference downloads")
    args = parser.parse_args()
    saved = ROOT.parent/"evidence/revised"
    cohort = {"first": "first", "second": "second", "wide": "0211"}[args.study]
    table = json.loads((saved/f"registered-{cohort}.json").read_bytes())
    collection = {"first": "full", "second": "auto", "wide": "demo"}[args.study]
    tiles = json.loads((saved/"review-tiles.json").read_bytes())[collection]
    if set(table) != set(tiles) or len(table) != (8 if args.study == "second" else 5):
        raise ValueError("Incomplete report")
    for key, expected in table.items():
        truth, guides, url, spacing = inputs(args.study, key, args)
        arrays, info = read_prediction(args.run/key, guides, url)
        expected = expected.copy()
        recording = expected.pop("measurement")
        for field in ("anchors_sha256", "fit", "sources", "volume"):
            compare(info[field], recording[field], key+"/"+field)
        compare([x["ct_sha256"] for x in info["windows"]],
                [x["ct_sha256"] for x in recording["windows"]], key+"/CT")
        compare(evaluate(truth, guides, arrays, spacing), expected, key)
        compare(review_score(arrays, truth), tiles[key]["register"], key+"/review")
        exact = info["array_sha256"] == recording["array_sha256"]
        print(key, "verified", "arrays exact" if exact else "array digests differ")


if __name__ == "__main__":
    main()
