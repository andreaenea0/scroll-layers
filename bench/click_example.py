"""Run a two-curve annotation example on native PHerc0800 from a checkout.

The two matched click sequences come from a public TIFXYZ. No other vertices
or reference grids are read by the tracer. All output goes to a new folder.
"""

import argparse
from contextlib import redirect_stdout
import io
import hashlib
import json
from pathlib import Path
import tempfile

from scroll_layers.cli import main as cli
from scroll_layers.points import to_collections
from scroll_layers.span import Guides
from scroll_layers.tifxyz import read_tifxyz


def prompt():
    data = (Path(__file__).resolve().parents[1]/"regions/first/guides.json").read_bytes()
    if hashlib.sha256(data).hexdigest() != "a44279611462cceda1dbfe7a5b423214fb1fbd8b7f205367429a77f2c47741cc":
        raise ValueError("Unexpected landmark input")
    doc = json.loads(data)["0800-small"]
    curves = Guides(doc["rows"][:2], doc["cols"][:9], [a[:9] for a in doc["xyz"][:2]])
    return curves, doc["volume_url"]


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True, help="new example directory")
    parser.add_argument("--cache", type=Path, required=True, help="native CT cache")
    parser.add_argument("--fetch", action="store_true", help="permit public CT downloads")
    args = parser.parse_args(argv)
    if args.out.exists() or args.out.is_symlink():
        parser.error("Choose a new --out directory")
    guides, url = prompt()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.out.parent) as temp:
        folder = Path(temp)/"example"
        folder.mkdir()
        points = folder/"clicks.json"
        anchors = folder/"anchors.json"
        surface = folder/"proposed.tifxyz"
        points.write_text(json.dumps(to_collections(guides), indent=2)+"\n", encoding="utf-8")
        cli(["points", "--file", str(points), "--ids", "1", "2", "--rows", "0", "12",
             "--out", str(anchors)])
        if Guides.read(anchors).digest() != guides.digest():
            raise ValueError("The interchange changed the input guides")
        command = ["span", "--anchors", str(anchors), "--fit", "register", "--volume", url,
                   "--cache", str(args.cache), "--out", str(surface),
                   "--review-points", str(folder/"review.json")]
        if args.fetch:
            command.append("--fetch")
        console = io.StringIO()
        with redirect_stdout(console):
            result = cli(command)
        stats = json.loads(console.getvalue())
        if result:
            print(json.dumps(stats, indent=2))
            return result
        xyz, valid, _ = read_tifxyz(surface)
        if valid.shape != guides.shape or xyz.shape != (*guides.shape, 3):
            raise ValueError("Wrong VC3D grid dimensions")
        points = json.loads((folder/"review.json").read_bytes())["collections"]["1"]["points"]
        if len(points) != (stats["review_tiles"]+4)//5 or len(points) != len(stats["marked"]):
            raise ValueError("Unexpected review queue")
        for i, site in enumerate(stats["marked"], 1):
            y, x = site["row"], site["col"]
            if not valid[y, x] or xyz[y, x].tolist() != points[str(i)]["p"]:
                raise ValueError("Review marker is off the saved surface")
        (folder/"acquisition.txt").write_text(url+"\n", encoding="utf-8")
        if args.out.exists() or args.out.is_symlink():
            raise FileExistsError(args.out)
        folder.rename(args.out)
    stats["surface"] = str(args.out/"proposed.tifxyz")
    stats["review_file"] = str(args.out/"review.json")
    print(json.dumps(stats, indent=2, allow_nan=False))
    print(f"Open {args.out/'proposed.tifxyz'} with the acquisition in {args.out/'acquisition.txt'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
