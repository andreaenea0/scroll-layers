"""Run check-edge with a real pair of accepted grids and verify both outcomes."""
import argparse
from contextlib import redirect_stdout
import io
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from scroll_layers.cli import _spacing, main as cli
from scroll_layers.proposals import central
from scroll_layers.spot import trim
from scroll_layers.tifxyz import read_tifxyz, write_tifxyz
from . import entry, example, spot_trial


def verify(path, expected):
    xyz, ok, _ = read_tifxyz(path)
    p, mask = expected
    if not (np.array_equal(mask, ok) and np.array_equal(xyz[mask], p[mask].astype("<f4"))):
        raise ValueError(f"Different surface in {path}")


def check(key, site, backend, fiber, out):
    chosen, other, which, counts = pair = spot_trial.read(key, site, backend, fiber)
    marker = spot_trial.request(key, *pair)["sites"].get("priority")
    with TemporaryDirectory() as folder:
        extra = Path(folder)/"fiber.tifxyz"
        write_tifxyz(extra, *(chosen if which else other),
                     voxel_um=_spacing(site["volume_url"], None))
        native = backend/"records"/key/"grid.npz"
        with redirect_stdout(io.StringIO()):
            code = cli(["check-edge", "--native-grid", str(native),
                        "--extra", str(extra), "--out", str(out)])
    report = json.loads((out/"report.json").read_text())
    if not marker:
        if code != 3 or (out/"inspect.json").exists() or (out/"if-rejected.tifxyz").exists():
            raise ValueError(f"{key} should have stopped")
        return [0, 0, 0]
    if code or report["candidate_faces"] != counts[which]:
        raise ValueError(f"{key} unexpected decision")
    verify(out/"candidate.tifxyz", chosen)
    rc = [report["marker"][k] for k in ("row", "col")]
    doc = json.loads((out/"inspect.json").read_text())
    p = doc["collections"]["1"]["points"]["1"]["p"]
    if rc != marker["rc"] or not np.allclose(p, marker["xyz"], rtol=0., atol=.003):
        raise ValueError(f"{key} marker moved")
    reject = trim(chosen, *rc)
    n = central(*reject)
    if n != report["trimmed_faces"] or bool(n) != (out/"if-rejected.tifxyz").is_dir():
        raise ValueError(f"{key} unexpected trim")
    if n:
        verify(out/"if-rejected.tifxyz", reject)
    return [1, counts[which], n]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--backend", type=Path, required=True)
    parser.add_argument("--fiber", type=Path, required=True)
    parser.add_argument("--subset", choices=("evaluation", "external", "reserve"),
                        default="evaluation")
    parser.add_argument("--id", default=example.EXAMPLE)
    dest = parser.add_mutually_exclusive_group(required=True)
    dest.add_argument("--out", type=Path, help="keep a single review in a new directory")
    dest.add_argument("--verify-all", action="store_true", help="use temporary outputs")
    args = parser.parse_args()
    sites = entry.inputs(args.cache, args.subset)
    if args.verify_all:
        total = np.zeros(3, dtype=int)
        for key in sorted(sites):
            with TemporaryDirectory() as folder:
                total += check(key, sites[key], args.backend, args.fiber, Path(folder)/"review")
        print(args.subset, len(sites), "markers, proposed, if all rejected", total.tolist())
    else:
        if args.id not in sites:
            parser.error("Unknown start ID for this subset")
        counts = check(args.id, sites[args.id], args.backend, args.fiber, args.out)
        print(args.id, "markers, proposed, if rejected", counts)


if __name__ == "__main__":
    main()
