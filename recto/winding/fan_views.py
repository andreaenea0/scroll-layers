"""Compare CT on the selected triangles in common PHerc. 1447 reference coordinates."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from PIL import Image
from scipy.ndimage import map_coordinates

from recto.stack.atlas_eval import Collector
from recto.stack.input import Scan
from recto.stack.layer_test import evaluate_mesh
from recto.stack.refit import Crop, adjust

from .data import read_xyz, sha
from .fan import CT, HIGH, LOW, SHAPE
from .fan_test import references
from .panels import grey, overlay
from .solver import frame, inside, unit


def view(q, scale=2):
    rows, cols = np.indices(tuple((np.array(q.shape[:2]) - 1) * scale))
    r, c = (rows + 0.5) / scale, (cols + 0.5) / scale
    pts, mask = evaluate_mesh(q, r, c)
    mask &= ((pts >= np.array(LOW) + 8) & (pts < np.array(HIGH) - 8)).all(-1)
    n = frame(q, inside(q), 0.68)
    d = unit(
        np.column_stack(
            [map_coordinates(ch, [r[mask], c[mask]], order=1) for ch in np.moveaxis(n, -1, 0)]
        )
    )
    if (np.linalg.norm(d, axis=1) < 0.99).any():
        raise ValueError("Check normals")
    return mask, pts[mask], d


def single(q, p, d):
    ctx = Collector(p - 8 * d, d, np.full(len(p), 16.0), output=True)
    try:
        h = ctx.read(q)
    finally:
        ctx.close()
    h = h[abs(h["cosine"]) >= 0.6]
    lo = np.full(len(p), np.inf)
    hi = -lo
    np.minimum.at(lo, h["ray"], h["depth"] - 8.0)
    np.maximum.at(hi, h["ray"], h["depth"] - 8.0)
    keep = np.isfinite(lo) & (hi - lo <= 0.05)
    shift = np.full(len(p), np.nan)
    shift[keep] = (lo[keep] + hi[keep]) * 0.5
    return shift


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
    mask = ((xy >= 0) & (xy < SHAPE[::-1])).all(-1)
    v = np.zeros(mask.shape, "u1")
    v[mask] = grey(raw[tuple(xy[mask, ::-1].T)])
    return Image.fromarray(v).convert("RGB"), a, z


def grid(name, folder, report, ct, refit):
    item = report["targets"][name]["best2"]
    if Path(item).name != item:
        raise ValueError("Check export name")
    q = read_xyz(folder / item).astype("f4")
    v = inside(q)
    q[~v] = -1
    if refit:
        n = frame(q, v, 0.68)[v, :2]
        p = q[v]
        center = (
            np.column_stack([np.full(len(p), 1120), 1180 - 840 * (p[:, 2] - LOW[2]) / 1535])
            + LOW[:2]
        )
        flip = bool(np.median((n * (p[:, :2] - center)).sum(1)) < 0)
        q, _ = adjust(ct, q, flip=flip)
    if sha(q) != report["components"][item]["sha256"]:
        raise ValueError("Check export digest")
    return item, q


def strip(images):
    w, h = images[0].size
    if not all(im.size == (w, h) for im in images):
        raise ValueError("Check chart sizes")
    out = Image.new(images[0].mode, (len(images) * (w + 4) - 4, h))
    for j, image in enumerate(images):
        out.paste(image, (j * (w + 4), 0))
    return out


def selected(raw, v, atlas, out, methods):
    ct = Crop(raw, np.array(LOW))
    result = {}
    for name, q in references(v, atlas):
        if not name.startswith("atlas") or name not in methods[0][1]["targets"]:
            continue
        k = name.rsplit("-", 1)[1]
        detail = k in ["389", "391", "392", "436", "526"]
        mask, p, d = view(q, 2 if detail else 1)
        ctrl, n = project(raw, p, d, mask, np.zeros(len(p)))
        r, c = np.where(mask)
        mid = np.median([r, c], axis=1)
        near = np.argmin((r - mid[0]) ** 2 + (c - mid[1]) ** 2)
        point = np.rint(p[near]).astype(int)
        data = dict(xyz=point.tolist(), reference=n)
        base = section(raw, point)
        surf = [ctrl]
        xy = [overlay(base, q, "#9ed7ff")] if detail else []
        for label, (folder, report, color, refit) in enumerate(methods):
            if refit and not detail:
                continue
            item, z = grid(name, folder, report, ct, refit)
            shift = single(z, p, d)
            image, count = project(raw, p, d, mask, shift)
            surf.append(image)
            data[str(label)] = [item, count]
            if detail:
                xy.append(overlay(base, z, color))
        strip(surf[:3]).save(out / f"fan-{k}-surface.png")
        if detail:
            strip([surf[0], *surf[3:]]).save(out / f"fan-{k}-refit.png")
            for j, panel in enumerate(xy):
                panel.save(out / f"fan-{k}-xy{j}.png")
        result[name] = data
    if len(result) != 16:
        raise ValueError("Check ATLAS inventory")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--ct", type=Path, required=True)
    parser.add_argument("--fetch", type=Path, required=True)
    parser.add_argument("--atlas", type=Path, required=True)
    parser.add_argument(
        "--fan", type=Path, nargs=3, metavar=("GRIDS", "RAW", "REFIT"), required=True
    )
    parser.add_argument(
        "--holo", type=Path, nargs=3, metavar=("GRIDS", "RAW", "REFIT"), required=True
    )
    args = parser.parse_args()
    raw = np.load(args.ct, mmap_mode="r", allow_pickle=False)
    if raw.shape != SHAPE or hashlib.sha256(raw).hexdigest() != CT:
        raise ValueError("Check raw crop")
    v = Scan(1447, args.fetch, online=True)
    methods = []
    for refit in (False, True):
        for (root, a, b), color in [(args.fan, "#46ffcd"), (args.holo, "#ffc24a")]:
            report = json.loads((b if refit else a).read_text())
            methods.append((root, report, color, refit))
    args.out.mkdir(parents=True)
    result = selected(raw, v, args.atlas, args.out, methods)
    (args.out / "views.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result))


if __name__ == "__main__":
    main()
