"""Run a 49-mark draft from a published volume without loading a target mesh."""
import argparse
from pathlib import Path
import tempfile

import numpy as np

from regions.fourth import SCANS
from regions.regions import ROOT, encode
from regions.transport import read, read_marks
from scroll_layers.cli import main as cli
from scroll_layers.draft_cli import _read


def run(case, out, cache, support="strict", fetch=False, compare=None):
    doc = read_marks(ROOT/"transport-data")[case]
    scan = case.split("-")[0]
    volume = SCANS[scan][0].split("-")[0]
    with tempfile.TemporaryDirectory() as temp:
        file = Path(temp)/"marks.json"
        file.write_bytes(encode(doc))
        args = ["draft", "--fit", "transport", "--volume-id", volume, "--policy", "uniform",
                "--budget", "16", "--anchors", str(file), "--cache", str(cache),
                "--support", support, "--out", str(out)]
        code = cli(args+(["--fetch"] if fetch else []))
    if code:
        return code
    state, info = _read(out)
    points = np.asarray(doc["xyz"], dtype="<f4").reshape(-1, 3)
    if not np.array_equal(state["xyz"][state["fixed"]], points):
        raise ValueError("Changed initial positions")
    if compare is not None:
        rec, meta = read(case, doc, compare)
        for k, field in (("xyz", "xyz"), ("prior", "prior"), ("valid", support),
                         ("fixed", "pin"), ("risk", "risk")):
            if not np.array_equal(state[k], rec[field]):
                raise ValueError("Inconsistent draft "+k)
        if info["transport"]["gain"] != meta["gain"]:
            raise ValueError("Different adjustment amplitude")
    return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", default="PHercParis4-B1", choices=sorted(read_marks(ROOT/"transport-data")))
    parser.add_argument("--cache", type=Path, default=Path("cache"))
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--support", choices=("strict", "compact"), default="strict")
    parser.add_argument("--fetch", action="store_true", help="permit public native CT downloads")
    parser.add_argument("--compare", type=Path, help="optionally compare against a local spatial study")
    args = parser.parse_args()
    return run(args.case, args.out, args.cache, args.support, args.fetch, args.compare)


if __name__ == "__main__":
    raise SystemExit(main())
