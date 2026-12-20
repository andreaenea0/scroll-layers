"""Exercise bounded repair on an unaltered public PHerc1447 TIFXYZ."""
import argparse
from contextlib import redirect_stdout
import hashlib
import io
import json
from pathlib import Path
import tempfile

import numpy as np

from regions.followup import ROOT, frozen, source_grid
from scroll_layers.cli import main as cli
from scroll_layers.points import read_collections
from scroll_layers.tifxyz import read_tifxyz


KEY = "20250502184201-on-20250521151220-8.64um.tifxyz"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True, help="new example directory")
    parser.add_argument("--cache", type=Path, required=True, help="native CT cache")
    parser.add_argument("--meshes", type=Path, help="mesh cache, default CACHE/mesh")
    parser.add_argument("--fetch", action="store_true", help="permit public reference and CT downloads")
    args = parser.parse_args()
    if args.out.exists() or args.out.is_symlink():
        parser.error("Choose a new --out directory")
    plan = json.loads((ROOT.parent/"evidence/auto-plan.json").read_bytes())["selection"]
    spec, _ = frozen(ROOT/"second", plan)
    record = spec["PHerc1447"]
    src = record["sources"][KEY]
    meshes = args.meshes or args.cache/"mesh"
    source_grid("PHerc1447", KEY, src, meshes, args.fetch)
    surface = meshes/"PHerc1447"/KEY
    original, measured, _ = read_tifxyz(surface)
    url, = {v["volume_url"] for v in record["chosen"].values()}
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.out.parent) as tmp:
        folder = Path(tmp)/"example"
        folder.mkdir()
        dest, points = folder/"proposed.tifxyz", folder/"review.json"
        # This registered source extends past the acquired Z range.
        # Keep *all* original points, and skip repairs with clipped collars.
        options = ["holes", "--surface", str(surface), "--volume", url, "--cache", str(args.cache),
                   "--preserve-outside", "--review-points", str(points), "--out", str(dest)]
        if args.fetch:
            options.append("--fetch")
        stream = io.StringIO()
        with redirect_stdout(stream):
            code = cli(options)
        report = json.loads(stream.getvalue())
        if code:
            print(json.dumps(report, indent=2))
            return code
        stored, valid, _ = read_tifxyz(dest)
        if not valid[measured].all() or not np.array_equal(stored[measured], original[measured]):
            raise ValueError("Original data changed")
        markers = json.loads(points.read_bytes())["collections"]["1"]["points"]
        if len(read_collections(points)) != 1 or len(markers) != len(report["review"]):
            raise ValueError("Cannot reimport review points")
        for i, row in enumerate(report["review"], 1):
            y, x = row["row"], row["col"]
            if measured[y, x] or not valid[y, x] or stored[y, x].tolist() != markers[str(i)]["p"]:
                raise ValueError("Unexpected location of the review marker")
        report.update(surface="proposed.tifxyz", review_points="review.json",
                      stored_sha256=hashlib.sha256(stored.astype("<f4").tobytes()).hexdigest())
        (folder/"report.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
        (folder/"acquisition.txt").write_text(url+"\n", encoding="utf-8")
        if args.out.exists() or args.out.is_symlink():
            raise FileExistsError(args.out)
        folder.rename(args.out)
    print(f"Preserved {int(measured.sum())} original vertices, "
          f"proposed {int((valid & ~measured).sum())} additions in {len(markers)} holes")
    print(f"Open {args.out/'proposed.tifxyz'} with the acquisition in {args.out/'acquisition.txt'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
