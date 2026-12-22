"""Join the constraints of several blocks into one file of each kind: python -m recto.axisfree.merge OUT BLOCK [BLOCK ...]

BLOCK is an output folder of `python -m recto.axisfree`. Every collection gets the name of its block in front and every
point a number of its own: the ingest of the spiral fit refuses a file in which two collections share one. With
`--umbilicus`, a chain that does not end farther from it than it starts is dropped. This is the only use of a centre
line, and it needs no other."""

import argparse
import itertools
import json
from pathlib import Path

import numpy as np

CHAINS = ("relative_windings", "relative_windings_sure")
KINDS = (*CHAINS, "same_winding", "same_winding_sure", "check_by_eye")


def umbilicus(path, scale=1.0):
    """z, y, x of the control points in voxels of level zero, sorted by z. From a file of the spiral fit or of VC3D."""
    found = json.loads(Path(path).read_text(encoding="utf-8"))
    if isinstance(found, dict):
        name = next((k for k in ("control_points", "points") if k in found), None)
        if name is None:
            raise ValueError(f"{path} is no umbilicus: neither control_points nor points in it")
        found = found[name]
    points = np.array([[p[k] for k in "zyx"] for p in found], float) * scale
    return points[np.argsort(points[:, 0])]


def outward(points, centre):
    """Whether a chain of x, y, z points ends farther from the centre line than it starts."""
    x, y, z = np.array([points[0], points[-1]], float).T
    distance = np.hypot(y - np.interp(z, *centre.T[[0, 1]]), x - np.interp(z, *centre.T[[0, 2]]))
    return bool(distance[1] > distance[0])


def merge(kind, blocks, centre=None):
    """One document from the same file of every block, and how many chains ran inward."""
    joined, count, inward = {}, 0, 0
    for block in blocks:
        document = json.loads((block / f"{kind}.json").read_text(encoding="utf-8"))
        for collection in document["collections"].values():
            points = list(collection["points"].values())
            if centre is not None and kind in CHAINS and not outward([p["p"] for p in points], centre):
                inward += 1
                continue
            numbered = {str(count + i): p for i, p in enumerate(points, 1)}
            count += len(points)
            name = f"{block.name}_{collection['name']}"
            joined[str(len(joined) + 1)] = {**collection, "name": name, "points": numbered}
    return {"vc_pointcollections_json_version": "1", "collections": joined}, inward


def main():
    a = argparse.ArgumentParser(prog="python -m recto.axisfree.merge", description=__doc__.split("\n\n")[0])
    a.add_argument("out", type=Path, help="new folder")
    a.add_argument("blocks", type=Path, nargs="+", help="output folders, each with a name of its own")
    a.add_argument("--umbilicus", type=Path, help="umbilicus.json of the spiral fit, to drop chains that run inward")
    a.add_argument(
        "--umbilicus-scale", type=float, default=1.0, help="its voxels in voxels of level zero, 4 for level 2"
    )
    a = a.parse_args()
    blocks = [b.resolve() for b in a.blocks]
    if len({b.name for b in blocks}) < len(blocks):
        raise SystemExit("Two blocks have the same name")
    centre = umbilicus(a.umbilicus, a.umbilicus_scale) if a.umbilicus else None
    kinds = [k for k in KINDS if any((b / f"{k}.json").exists() for b in blocks)]
    for kind, block in itertools.product(kinds, blocks):
        if not (block / f"{kind}.json").exists():
            raise SystemExit(f"{kind}.json is missing in {block}")
    a.out.mkdir(parents=True)
    for kind in kinds:
        document, inward = merge(kind, blocks, centre)
        (a.out / f"{kind}.json").write_text(json.dumps(document), encoding="utf-8")
        found = document["collections"].values()
        dropped = f", {inward} chains that ran inward left out" if inward else ""
        print(f"{kind}: {len(found)} collections, {sum(len(c['points']) for c in found)} points{dropped}")


if __name__ == "__main__":
    main()
