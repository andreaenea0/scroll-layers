"""Run a real Inpaint refit through the installed command and verify the saved patch."""
import argparse
import json
from pathlib import Path

import numpy as np

from scroll_layers.cli import main as cli
from scroll_layers.tifxyz import read_tifxyz, write_tifxyz
from .refit_trial import read_cases, read_saved, revision, volume


def example(cache, ct, out, key, fetch=False, study=None, support="strict"):
    cases = read_cases(cache, fetch, False)
    if key not in cases:
        raise ValueError("Unknown public run")
    scan, segment, labels, base, fill, pitch, _ = cases[key]
    _, url, um = volume(scan, ct, fetch)
    out.mkdir(parents=True)
    for name, grid in (("original", base), ("fill", fill)):
        write_tifxyz(out/(name+".tifxyz"), grid, (grid >= 0).all(-1), pitch=(pitch, pitch),
                     voxel_um=um)
    result = out/"proposal"
    argv = ["refit", "--original", str(out/"original.tifxyz"), "--fill", str(out/"fill.tifxyz"),
            "--out", str(result), "--volume", url, "--cache", str(ct), "--support", support]
    code = cli(argv+(["--fetch"] if fetch else []))
    if code not in (0, 3):
        raise ValueError("Refit command failed")
    report = json.loads((result/"report.json").read_bytes())
    if code == 0:
        q, valid, info = read_tifxyz(result/"surface.tifxyz")
        if (info["proposal"] != report or
                not np.array_equal(q[labels == 0], base[labels == 0])):
            raise ValueError("Changed original positions or inconsistent report")
        points = json.loads((result/"inspect.json").read_bytes())["collections"]["1"]["points"]
        if len(report["review"]) != len(points):
            raise ValueError("Queue and point collection disagree")
        for i, marker in enumerate(report["review"], 1):
            y, x = marker["row"], marker["col"]
            if (not labels[y, x] or not valid[y, x] or points[str(i)]["p"] != q[y, x].tolist()
                    or np.array_equal(q[y, x], fill[y, x])):
                raise ValueError("Invalid inspection point")
    else:
        if report["changed"] or report["review"]:
            raise ValueError("Inconsistent abstention")
        q = fill.copy()
    if study is not None:
        path = study/(key.replace("/", "-")+".npz")
        prediction, _ = read_saved(path, key, cases[key], revision())
        # The study counts an omitted component as an unchanged baseline.
        skip = (labels > 0) & (q[..., 0] < 0.)
        q[skip] = fill[skip]
        if not np.array_equal(q, prediction[support]):
            raise ValueError("Study and CLI coordinates differ")
    (out/"acquisition.txt").write_text(url+"\n", encoding="utf-8")
    return code


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--cache", type=Path, default=Path("cache/inpaint"))
    parser.add_argument("--ct-cache", type=Path)
    parser.add_argument("--case", default="runs/PHerc0800/20251028220042")
    parser.add_argument("--support", choices=("strict", "compact"), default="strict")
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--study", type=Path)
    args = parser.parse_args()
    code = example(args.cache, args.ct_cache or args.cache, args.out, args.case, args.fetch,
                   args.study, args.support)
    if code == 3:
        print("No changes survived. See the report in the proposal directory.")


if __name__ == "__main__":
    main()
