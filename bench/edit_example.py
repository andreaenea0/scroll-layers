"""Replay a simulated review on a PHerc0800 crop using the actual CLI.

The surface is reconstructed from the 36 sparse landmarks first. Only the
independent scoring and simulated correction phase opens the reference mesh.
"""
import argparse
from contextlib import redirect_stdout
import hashlib
import io
import json
from pathlib import Path
import tempfile
import numpy as np

from regions.edits import answer, decision, requests
from regions.lattice import sparse
from regions.quality import Target
from regions.regions import ROOT
from scroll_layers.cli import main as cli
from scroll_layers.draft_cli import _read
from scroll_layers.tifxyz import read_tifxyz


NAME = "0800-small"
ID = "20250521135224"


def run(command):
    stdout = io.StringIO()
    with redirect_stdout(stdout):
        code = cli(command)
    result = json.loads(stdout.getvalue())
    if code:
        raise ValueError(f"Unable to create the requested example {result}")
    return result


def create(args, folder):
    raw = (ROOT/"first/guides.json").read_bytes()
    if hashlib.sha256(raw).hexdigest() != "a44279611462cceda1dbfe7a5b423214fb1fbd8b7f205367429a77f2c47741cc":
        raise ValueError("Unexpected guide set")
    doc = sparse(json.loads(raw)[NAME])
    path = folder/"marks.json"
    path.write_text(json.dumps(doc, allow_nan=False, indent=2)+"\n")
    shared = ["--cache", str(args.cache), "--volume-id", ID]
    if args.fetch:
        shared.append("--fetch")
    base = folder/"initial"
    run(["draft", "--anchors", str(path), "--fit", "lattice", "--support", args.support,
         "--budget", "16", "--out", str(base), *shared])
    data, meta = _read(base)
    valid = data["valid"]
    asks = requests(NAME, data, data["fixed"], valid)
    if asks["mixed"] != meta["sites"]:
        raise ValueError("Different review priorities")
    # Only the simulated reviewer and the scorer may use the target below.
    from .guide_panels import inputs
    ref, _, url, um = inputs("first", NAME, args)
    if url.rstrip("/").removesuffix("/0")+"/0" != meta["volume"]:
        raise ValueError("Acquisition mismatch")
    response = answer(NAME, data["xyz"], {"mixed": asks["mixed"]}, ref)["answers"]["mixed"]
    sites, new, info = decision(response, 16)
    document = json.loads((base/"inspect.json").read_bytes())
    for i, value in enumerate(response["values"], 1):
        if value is not None:
            document["collections"]["1"]["points"][str(i)]["p"] = value
    edited = folder/"edited.json"
    edited.write_text(json.dumps(document, allow_nan=False, indent=2)+"\n")
    revised = folder/"revised"
    if not len(new):
        raise ValueError("No edit requested")
    record = run(["revise", "--draft", str(base), "--edited", str(edited), "--out", str(revised), *shared])
    corrected, update = _read(revised)
    if (update["previous"] != meta["surface_uuid"]
            or not np.array_equal(new, corrected["xyz"][tuple(sites.T)])
            or not np.array_equal(corrected["xyz"][data["fixed"]], data["xyz"][data["fixed"]])):
        raise ValueError("Edited or fixed coordinates changed")
    metric = Target(ref, doc["rows"], um)
    measures = {}
    measures["spline"], _ = metric.coverage(data["prior"], np.ones_like(valid))
    for label, src in (("initial", base), ("revised", revised)):
        grid, ok, _ = read_tifxyz(src/"surface.tifxyz")
        if label == "initial":
            measures[label], before = metric.coverage(grid, ok)
        else:
            measures[label], _ = metric.coverage(grid, ok, before)
    if measures["revised"]["irregular"] or measures["revised"]["faces"] != record["faces"]:
        raise ValueError("Invalid reviewed surface")
    report = dict(case=NAME, input=doc["volume_url"], support=args.support,
                  fixed=int(data["fixed"].sum()), simulated=True, **info,
                  retained=int(corrected["valid"][tuple(sites.T)].sum()), methods=measures)
    (folder/"measures.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--meshes", type=Path)
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--support", choices=("compact", "strict"), default="strict")
    args = parser.parse_args()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    if args.out.exists() or args.out.is_symlink():
        parser.error("Choose a new --out directory")
    with tempfile.TemporaryDirectory(dir=args.out.parent) as tmp:
        folder = Path(tmp)/"trial"
        folder.mkdir()
        result = create(args, folder)
        if args.out.exists() or args.out.is_symlink():
            raise FileExistsError(args.out)
        folder.rename(args.out)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
