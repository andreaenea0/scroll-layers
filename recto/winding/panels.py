"""Show the sampled surface and its intersection with the native CT plane."""

import argparse
import json
from pathlib import Path
import numpy as np
from PIL import Image, ImageDraw

from .data import sample, read_xyz, source_mesh
from .physical import crossings
from .restore import inputs, dataset
from .solver import bracket, faces, unit


def grey(x):
    return np.rint(((x - 36.0) * 255.0 / 142.0).clip(0, 255)).astype(np.uint8)


def rays(f, r, c, step=16, w=32, h=20, max_span=80):
    y, x = np.indices((h * step, w * step))
    row = r - h // 2 + (y + 0.5) / step
    col = c - w // 2 + (x + 0.5) / step
    j, i = row.astype(int), col.astype(int)
    ok = f["ok"] & (f["span"] > 4) & (f["span"] < max_span)
    valid = ok[j, i] & ok[j + 1, i] & ok[j, i + 1] & ok[j + 1, i + 1]
    u, v = (col - i)[valid, None], (row - j)[valid, None]
    j, i = j[valid], i[valid]

    def at(q):
        return (1.0 - v) * ((1.0 - u) * q[j, i] + u * q[j, i + 1]) + v * (
            (1.0 - u) * q[j + 1, i] + u * q[j + 1, i + 1]
        )

    p = at(f["Q"])
    d = unit(at(f["N"]))
    span = at(f["span"][..., None])[:, 0]
    return p, d, span, valid


def surface(volumes, ray, q):
    p, d, t, valid = ray
    # Same 8-voxel allowance beyond each bracket for all comparison surfaces.
    z = crossings(p - 8.0 * d, d, t + 16.0, q) - 8.0
    keep = np.isfinite(z)
    result = np.zeros(valid.shape, dtype=np.uint8)
    index = np.flatnonzero(valid)[keep]
    xyz = p[keep] + d[keep] * z[keep, None]
    result.flat[index] = grey(sample(volumes, "raw", xyz))
    return Image.fromarray(result), int(keep.sum())


def section(q, z):
    y, x = np.nonzero(faces(q))
    quad = np.stack([q[y, x], q[y + 1, x], q[y + 1, x + 1], q[y, x + 1]], axis=1)
    tri = quad[:, [[0, 1, 2], [0, 2, 3]]].reshape(-1, 3, 3)
    delta = tri[..., 2] - z
    keep = (delta.min(1) <= 0.0) & (delta.max(1) > 0.0)
    tri, delta = tri[keep], delta[keep]
    pos = delta > 0
    i, j = np.nonzero(pos != np.roll(pos, -1, axis=1))
    u = (j + 1) % 3
    t = delta[i, j] / (delta[i, j] - delta[i, u])
    xy = tri[i, j, :2] + t[:, None] * (tri[i, u, :2] - tri[i, j, :2])
    return xy.reshape(-1, 2, 2)


def xy(volumes, xyz, width=256, height=160):
    x, y, z = np.rint(xyz).astype(int)
    start = np.array([x - width // 2, y - height // 2])
    i, j = np.indices((height, width))
    pos = np.stack([j + start[0], i + start[1], np.full_like(i, z)], axis=-1)
    im = Image.fromarray(grey(sample(volumes, "raw", pos))).convert("RGB")
    return im, start, z


def overlay(base, q, color):
    im, start, z = base
    overlay = Image.new("RGBA", (im.width * 4, im.height * 4))
    draw = ImageDraw.Draw(overlay)
    lines = (section(q, z) - start + 0.5) * 4
    for p, r in lines:
        draw.line((*p, *r), fill=(7, 16, 25, 196), width=10)
    for p, r in lines:
        draw.line((*p, *r), fill=color, width=5)
    layer = overlay.resize(im.size, Image.Resampling.LANCZOS)
    out = im.copy()
    out.paste(layer, (0, 0), layer)
    return out.resize((im.width * 2, im.height * 2), Image.Resampling.NEAREST)


def compare(i, row, col, identifier, v, folder, vc, out, side="in"):
    a = source_mesh(i - 1, v)[0]
    b = source_mesh(i + 1, v)[0]
    f = bracket(a, b)
    ray = rays(f, row, col)
    point = f["Q"][row, col] + 0.5 * f["N"][row, col] * f["span"][row, col]
    view = xy(v, point)
    seed = i + 1 if side == "in" else i - 1
    grids = [
        source_mesh(i, v)[0],
        read_xyz(vc / f"{seed}-{side}-d"),
        read_xyz(folder / "review.tifxyz"),
    ]
    counts = []
    for n, (q, color) in enumerate(zip(grids, ["#8ad6ec", "#ffc867", "#66ecc1"])):
        image, valid = surface(v, ray, q)
        image.save(out / f"wind{identifier}-surface-{n}.png")
        overlay(view, q, color).save(out / f"wind{identifier}-xy-{n}.png")
        counts.append(valid)
    return dict(
        id=identifier,
        winding=i,
        seed=seed,
        side=side,
        row=row,
        col=col,
        center=np.rint(point).astype(int).tolist(),
        samples=counts,
    )


WINDOWS = [
    [46, 111, 100, 1, "in"],
    [46, 146, 200, 2, "in"],
    [46, 175, 301, 3, "in"],
    [30, 133, 90, 4, "in"],
    [56, 188, 254, 5, "in"],
    [34, 172, 186, 6, "out"],
    [36, 142, 128, 7, "in"],
    [24, 168, 155, 8, "in"],
]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study", type=Path)
    parser.add_argument("test", type=Path)
    parser.add_argument("vc", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--ids", nargs="+", type=int)
    inputs(parser)
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    for i, r, c, n, d in WINDOWS:
        if args.ids and n not in args.ids:
            continue
        folder = args.study if i == 46 else args.test / str(i)
        detail = compare(i, r, c, n, dataset(args), folder, args.vc, args.out, d)
        (args.out / f"wind{n}.json").write_text(json.dumps(detail, indent=2) + "\n")
        print(json.dumps(detail), flush=True)


if __name__ == "__main__":
    main()
