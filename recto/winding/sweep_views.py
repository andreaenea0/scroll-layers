"""PHerc. 139 reference, Scroll Layers and Trace surfaces in the same CT frame."""

import argparse
import json
from pathlib import Path

import numpy as np
from PIL import Image
from scipy.ndimage import map_coordinates

from recto.stack.input import Scan
from recto.stack.layer_test import evaluate_mesh

from .data import sha
from .drift import adjust
from .drift_test import LO139 as LOW
from .drift_test import crop
from .fan_views import single, strip
from .panels import grey, overlay
from .solver import frame, inside, unit
from .sweep_test import grid, refs, region

# Extremes and median on the 75 ATLAS patch differences before CT correction.
DETAIL = ("atlas-1-580", "atlas-2-37", "atlas-2-471", "atlas-1-691", "atlas-1-525")


def view(q, scale=2):
    rows, cols = np.indices(tuple((np.array(q.shape[:2]) - 1) * scale))
    r, c = (rows + 0.5) / scale, (cols + 0.5) / scale
    pts, mask = evaluate_mesh(q, r, c)
    mask &= region(pts)
    n = frame(q, inside(q), 0.68)
    d = unit(
        np.column_stack(
            [map_coordinates(ch, [r[mask], c[mask]], order=1) for ch in np.moveaxis(n, -1, 0)]
        )
    )
    if (np.linalg.norm(d, axis=1) < 0.99).any():
        raise ValueError("Check normals")
    i, j = np.where(mask)
    return mask[i.min() : i.max() + 1, j.min() : j.max() + 1], pts[mask], d


def project(raw, p, d, mask, shift):
    active = np.isfinite(shift)
    points = p[active] + d[active] * shift[active, None]
    val = map_coordinates(raw, (points - LOW)[:, ::-1].T, order=1, output=np.float32)
    a = np.zeros(len(active), dtype="u1")
    a[active] = grey(val)
    im = np.zeros(mask.shape, dtype="u1")
    im[mask] = a
    return Image.fromarray(im), int(active.sum())


def section(raw, p):
    x, y, z = map(int, p)
    a = np.array([x - 128, y - 80])
    i, j = np.indices((160, 256))
    xy = np.stack([a[0] + j, a[1] + i, np.full_like(i, z)], axis=-1) - LOW
    mask = ((xy >= 0) & (xy < raw.shape[::-1])).all(-1)
    v = np.zeros(mask.shape, "u1")
    v[mask] = grey(raw[tuple(xy[mask, ::-1].T)])
    return Image.fromarray(v).convert("RGB"), a, z


def selected(raw, v, atlas, out, methods):
    result = {}
    for name, q in refs(v, atlas):
        if name not in DETAIL:
            continue
        tag = name[6:]
        mask, p, d = view(q)
        control, n = project(raw, p, d, mask, np.zeros(len(p)))
        r, c = np.where(mask)
        mid = np.median([r, c], axis=1)
        near = np.argmin((r - mid[0]) ** 2 + (c - mid[1]) ** 2)
        point = np.rint(p[near]).astype(int)
        data = dict(xyz=point.tolist(), reference=n)
        base = section(raw, point)
        surf = [control]
        xy = [overlay(base, q, "#9ed7ff")]
        for label, (folder, report, color, correct) in enumerate(methods):
            key = report["targets"][name]["best2"]
            if Path(key).name != key:
                raise ValueError("Check grid name")
            z = grid(key, folder)
            if correct:
                z, _ = adjust(z, raw, LOW, (3100, 3450))
            if sha(z) != report["components"][key]["sha256"]:
                raise ValueError("Check geometry digest")
            image, count = project(raw, p, d, mask, single(z, p, d))
            surf.append(image)
            data[str(label)] = [key, count]
            xy.append(overlay(base, z, color))
        strip(surf[:3]).save(out / f"sweep-{tag}-surface.png")
        strip([surf[0], *surf[3:]]).save(out / f"sweep-{tag}-fit.png")
        for j, panel in enumerate(xy):
            panel.save(out / f"sweep-{tag}-xy{j}.png")
        result[name] = data
    if set(result) != set(DETAIL):
        raise ValueError("Check reference list")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--ct", type=Path, required=True)
    parser.add_argument("--fetch", type=Path, required=True)
    parser.add_argument("--atlas", type=Path, required=True)
    parser.add_argument(
        "--sweep", type=Path, nargs=3, metavar=("GRIDS", "RAW", "FIT"), required=True
    )
    parser.add_argument(
        "--trace", type=Path, nargs=3, metavar=("GRIDS", "RAW", "FIT"), required=True
    )
    args = parser.parse_args()
    v = Scan(139, args.fetch, online=True)
    raw, _ = crop(v, args.ct, 139)
    methods = []
    for correct in (False, True):
        for (root, a, b), color in [(args.sweep, "#46ffcd"), (args.trace, "#ffc24a")]:
            report = json.loads((b if correct else a).read_text())
            methods.append((root, report, color, correct))
    args.out.mkdir(parents=True)
    result = selected(raw, v, args.atlas, args.out, methods)
    (args.out / "views.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result))


if __name__ == "__main__":
    main()
