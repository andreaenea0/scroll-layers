"""Exercise an editable review with the official native VC object tools.

Run bench.edit_example before this test. Simulate the same movements on
a copy of the collection that has passed through the native object store.
Re-export the changed positions through a second, independent store and
require identical geometry when they are supplied to revise.
"""
import argparse
import json
from pathlib import Path
import tempfile

import numpy as np

from scroll_layers.draft_cli import _read
from scroll_layers.points import read_collections
from scroll_layers.store_cli import _execute
from .edit_example import ID, run


def replay(args):
    trial = args.run.resolve(strict=True)
    binaries = args.bin.resolve(strict=True)
    cache = args.cache.resolve(strict=True)
    _, meta = _read(trial/"initial")
    source = read_collections(trial/"edited.json")[1]
    expected, _ = _read(trial/"revised")
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        first = run(["vc3d-store", "--draft", str(trial/"initial"), "--volume-id", ID,
                     "--bin", str(binaries), "--out", str(folder/"first.vcobj")])
        key = first["review_uuid"]
        if key != meta["review_uuid"] or key != source["uuid"]:
            raise ValueError("Unexpected review identity")
        _execute(binaries/"vc_object_export", folder, "--db", "first.vcobj", "--uuid", key,
                 "--output", "initial.json")
        raw = json.loads((folder/"initial.json").read_bytes())
        points = raw["collections"]["1"]["points"]
        if points.keys() != source["points"].keys():
            raise ValueError("Changed point IDs")
        for i, record in points.items():
            record["p"] = source["points"][i]["p"]
        (folder/"changed.json").write_text(json.dumps(raw, allow_nan=False))
        _execute(binaries/"vc_object_ingest", folder, "--db", "changed.vcobj", "--author", "Scroll Layers",
                 "--no-progress", "--volume-uuid", ID, "--scale-factor", "1",
                 "--point-collections", "changed.json")
        _execute(binaries/"vc_object_export", folder, "--db", "changed.vcobj", "--uuid", key,
                 "--output", "export.json")
        result = run(["revise", "--draft", str(trial/"initial"), "--edited", str(folder/"export.json"),
                      "--out", str(folder/"revision"), "--volume-id", ID, "--cache", str(cache)])
        actual, _ = _read(folder/"revision")
        for field in ("xyz", "valid", "prior", "fixed"):
            if not np.array_equal(expected[field], actual[field]):
                raise ValueError(f"{field} changed during store replay")
        last = run(["vc3d-store", "--draft", str(folder/"revision"), "--volume-id", ID,
                    "--bin", str(binaries), "--out", str(folder/"last.vcobj")])
        if last["review_uuid"] == key:
            raise ValueError("A new revision must start a new review collection")
        return dict(vertices=last["vertices"], faces=last["faces"], edited=len(result["changes"]),
                    before_markers=first["markers"], after_markers=last["markers"],
                    positions_identical=True, mask_identical=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path, required=True)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--bin", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(replay(args), indent=2))


if __name__ == "__main__":
    main()
