"""Score exported meshes in a second pass that loads the reference only here."""

import argparse
import json
from pathlib import Path

import numpy as np

from recto.winding.data import read_xyz, sha
from recto.winding.evaluate import distances, score
from recto.winding.solver import faces, inside
from recto.winding.restore import inputs
from .input import SCANS, scan
from .trace import area


def centroids(q, pitch):
    """Two triangle centroids and areas for each complete quad, in cm²."""
    y, x = np.where(faces(q))
    a = q[y, x]
    b = q[y + 1, x]
    c = q[y + 1, x + 1]
    d = q[y, x + 1]
    center = np.concatenate([(a + b + c) / 3, (a + c + d) / 3])
    normal = np.concatenate([np.cross(b - a, c - a), np.cross(c - a, d - a)])
    weights = 0.5 * (pitch * 1e-4) ** 2 * np.linalg.norm(normal, axis=1)
    return center, weights


def area_at(source, target, pitch):
    x, w = centroids(source, pitch)
    d = distances(x, target)
    return dict(
        total=float(w.sum()),
        within2=float(w[d <= 2].sum()),
        within4=float(w[d <= 4].sum()),
    )


def compare(ref, q, pitch):
    out = score(ref, q)
    out["cm2"] = area(q, pitch)
    out["reference_area_cm2"] = area_at(ref, q, pitch)
    out["proposal_area_cm2"] = area_at(q, ref, pitch)
    return out


def evaluate(data, folder, index, vc=None):
    report = json.loads((folder / "report.json").read_text(encoding="utf-8"))
    cfg = report["inputs"]
    lo, hi = cfg["lower"][0], cfg["upper"][0]
    rank = index - lo
    if (
        cfg["scroll"] != data.number
        or cfg["volume"] != data.plan["volume"]
        or cfg["missing"] != 3
        or hi - lo != 4
        or not 1 <= rank <= 3
    ):
        raise ValueError("Check volume, target and gap")
    for idx, digest in [cfg["lower"], cfg["upper"]]:
        if data.plan["meshes"][str(idx)]["xyz_sha256"] != digest:
            raise ValueError("Unexpected bounding surface")
    ref = data.grid(index)[0]
    results = dict(
        scroll=data.number,
        winding=index,
        reference_sha256=sha(ref),
        vertices=int(inside(ref).sum()),
        methods={},
    )
    for name in ["uniform", "local", "layer"]:
        key = f"{name}-{rank}"
        expected = report["surfaces"][key]["xyz_sha256"]
        if expected is None:
            results["methods"][name] = dict(outcome="empty", recall2=0.0)
            continue
        q = read_xyz(folder / (key + ".tifxyz"))
        if sha(q) != expected:
            raise ValueError("Saved coordinates changed")
        results["methods"][name] = compare(ref, q, data.pitch)
    if vc is not None:
        for i, side, n in [(lo, "out", rank), (hi, "in", 4 - rank)]:
            method = "vc_" + side
            receipt = vc / f"{i}-{side}.json"
            path = vc / f"{i}-{side}-{n}.tifxyz"
            if not receipt.is_file() or not path.is_dir():
                results["methods"][method] = dict(outcome="missing files", recall2=None)
                continue
            meta = json.loads(receipt.read_text(encoding="utf-8"))
            q = read_xyz(path)
            if (
                meta["scroll"] != data.number
                or meta["direction"] != side
                or meta["seed"] != i
                or meta["source"] != data.plan["meshes"][str(i)]["xyz_sha256"]
                or meta["steps"][n - 1] != sha(q)
            ):
                raise ValueError("Incompatible VC3D control")
            results["methods"][method] = compare(ref, q, data.pitch)
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scroll", type=int, choices=SCANS)
    parser.add_argument("folder", type=Path)
    parser.add_argument("reference", type=int)
    parser.add_argument("--vc", type=Path)
    inputs(parser)
    args = parser.parse_args()
    result = evaluate(scan(args), args.folder, args.reference, args.vc)
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
