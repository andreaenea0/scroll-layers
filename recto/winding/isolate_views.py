"""Direct CT of a separated PHerc. 139 component and alternative paths through a contact."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw
from scipy.ndimage import map_coordinates

from recto.stack.input import Scan
from recto.stack.layer_test import evaluate_mesh

from .contact import align
from .data import read_xyz, sample, sha
from .panels import grey, overlay, xy
from .polar import directions
from .regional_scan import (
    JANUARY,
    TRANSFORM,
    TRANSFORM_SHA,
    Grid,
    coordinates,
    source_file,
    warp,
)
from .solver import faces, frame, inside, unit


def windows(q, h=176, w=224):
    """Densest fixed-size rectangle on an eight-cell stride in each third below z=13952."""
    ok = faces(q)
    integral = np.pad(ok.cumsum(0, dtype=np.int32).cumsum(1, dtype=np.int32), ((1, 0), (1, 0)))
    cut = np.linspace(0, min(len(ok), (13952 - 7800) // 2), 4, dtype=int)
    for k, (a, b) in enumerate(zip(cut, cut[1:])):
        i = np.arange(a, b - h + 1, 8)[:, None]
        j = np.arange(0, ok.shape[1] - w + 1, 8)[None, :]
        count = integral[i + h, j + w] + integral[i, j] - integral[i + h, j] - integral[i, j + w]
        m, n = np.unravel_index(count.argmax(), count.shape)
        start = int(i[m, 0])
        left = int(j[0, n])
        yield k, start, left, q[start : start + h + 1, left : left + w + 1]


def portion(v, grid, tf, q, key, folder):
    h, w = np.array(q.shape[:2]) - 1
    r, c = np.indices((h * 2, w * 2))
    r = (r + 0.5) / 2
    c = (c + 0.5) / 2
    pts, mask = evaluate_mesh(q, r, c)
    norm = frame(q, inside(q), 0.68)
    d = unit(
        np.column_stack(
            [map_coordinates(ch, [r[mask], c[mask]], order=1) for ch in np.moveaxis(norm, -1, 0)]
        )
    )
    p = pts[mask]
    if np.min(np.linalg.norm(d, axis=1)) < 0.99:
        raise ValueError("Check normals")
    for label, offset in [("surface", 0), ("inset", 1.5), ("january", 1.5)]:
        positions = p + d * offset
        val = (
            sample(v, "raw", positions)
            if label != "january"
            else coordinates(grid, (warp(positions, tf) + 0.5) / 2 - 0.5)
        )
        image = np.zeros(mask.shape, dtype=np.uint8)
        image[mask] = grey(val)
        Image.fromarray(image).save(folder / f"separated-{key}-{label}.png")
    center = np.array([h / 2, w / 2])
    idx = np.argmin((r[mask] - center[0]) ** 2 + (c[mask] - center[1]) ** 2)
    point = np.rint(p[idx]).astype(int)
    section = xy(v, point, width=352, height=224)
    overlay(section, q, "#46ffcd").save(folder / f"separated-{key}-xy.png")
    return dict(sampled=int(mask.sum()), shape=list(mask.shape), xyz=point.tolist())


def separated(v, tifxyz, folder):
    q = read_xyz(tifxyz).astype(np.float32)
    if sha(q) != "25b984040a7b7c322a9900b32ec20afbf66b92b6a462068c447aa15d61853d89":
        raise ValueError("Check extended chart and five-source mask")
    source = source_file(TRANSFORM, v.cache, True).read_bytes()
    if hashlib.sha256(source).hexdigest() != TRANSFORM_SHA:
        raise ValueError("Check registration")
    tf = json.loads(source)
    grid = Grid(JANUARY, v.cache)
    results = []
    for k, i, j, part in windows(q):
        record = portion(v, grid, tf, part, k, folder)
        results.append(dict(row=i, col=j, **record))
    return results


def cuts(v, chart, trace, folder):
    """Draw the two paths on a shared unwarped XY slice, including gaps."""
    (x, y, zs, start, ctr), _ = align(chart, trace)
    c = np.arange(5400, 5701)
    d = directions(4096)[(c + start) % 4096]
    records = []
    for z in [5072, 5152, 5172]:
        i = np.flatnonzero(zs == z)[0]
        anchor = ctr + np.nanmedian(np.vstack([x[:, 5560], y[:, 5560]])) * d[160]
        base, lower, _ = xy(v, np.r_[anchor, z], width=416, height=416)
        for tag, radius, color in [("trace", y, "#ffc24a"), ("chart", x, "#46ffcd")]:
            over = Image.new("RGBA", (4 * base.width, 4 * base.height))
            draw = ImageDraw.Draw(over)
            a = radius[i, c]
            points = (ctr + d * a[:, None] - lower + 0.5) * 4
            for line_color, size in [((8, 16, 24, 195), 12), (color, 6)]:
                for k in np.flatnonzero(np.abs(np.diff(a)) <= 4):
                    draw.line([*points[k], *points[k + 1]], fill=line_color, width=size)
            layer = over.resize(base.size, Image.Resampling.LANCZOS)
            image = base.copy()
            image.paste(layer, (0, 0), layer)
            image.save(folder / f"fork-{z}-{tag}.png")
        records.append(dict(z=z, xy=lower.tolist()))
    return records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tifxyz", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--chart", type=Path, required=True)
    parser.add_argument("--trace", type=Path, required=True)
    parser.add_argument("--fetch", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True)
    v = Scan(139, args.fetch, online=True)
    result = dict(
        separated=separated(v, args.tifxyz, args.out),
        fork=cuts(v, args.chart, args.trace, args.out),
    )
    (args.out / "views.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
