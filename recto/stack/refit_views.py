"""Direct CT samples and transverse cuts at identical inputs in the matched refit test."""

import argparse
import json
from pathlib import Path

import numpy as np
from PIL import Image
from scipy.ndimage import map_coordinates

from recto.stack.export_views import boxes
from recto.stack.exports import released
from recto.stack.input import Scan
from recto.stack.layer_test import evaluate_mesh
from recto.stack.refit_test import crop, scale, solutions
from recto.winding.panels import grey, overlay
from recto.winding.solver import inside

# Original Interleaf boxes with at least one matched interior ATLAS target.
SITES = [(139, 46, 47, 0), (1447, 58, 60, 2), (1447, 60, 62, 0)]


def views(v, a, b, idx, path, out):
    lo = boxes(path, v.number, a, b)[idx]
    q = crop(released(path, v, a, b), lo, lo + 384, pad=16)
    ct, hx, u, _ = solutions(v, lo, q, scale(path, v.number, a, b))
    row, col = np.where(inside(q))
    k = np.linalg.norm(q[row, col] - (lo + 192), axis=-1).argmin()
    i, j = int(row[k]), int(col[k])
    center = np.rint(q[i, j]).astype(int)
    z = center[2]
    base = (Image.fromarray(grey(ct[z - lo[2]])).convert("RGB"), lo[:2], z)
    rr, cc = np.indices((288, 384))
    rr = i + (rr - 143.5) / 12
    cc = j + (cc - 191.5) / 12
    sites = {}
    for name, color, mesh in [
        ("input", "#ffc24a", q),
        ("hololock", "#72b5ff", hx),
        ("refit", "#46ffcd", u),
    ]:
        pts, offered = evaluate_mesh(mesh, rr, cc)
        idxs = (pts[offered] - lo)[:, ::-1].T
        values = map_coordinates(ct, idxs, order=1, output=np.float32)
        pixels = np.zeros(rr.shape, np.uint8)
        pixels[offered] = grey(values)
        sites[name] = int(offered.sum())
        Image.fromarray(pixels).save(out / f"refit-{a}-{name}-surface.png")
        overlay(base, mesh, color).save(out / f"refit-{a}-{name}-xy.png")
    return dict(origin=lo.tolist(), center=center.tolist(), row=i, column=j, sampled=sites)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--fetch", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True)
    results = {}
    for n, a, b, k in SITES:
        v = Scan(n, args.fetch, online=True)
        results[str(a)] = views(v, a, b, k, args.archive, args.out)
    (args.out / "views.json").write_text(
        json.dumps(results, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
