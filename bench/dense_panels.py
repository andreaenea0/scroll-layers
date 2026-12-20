"""Show the six preselected surface samples and matched transverse CT cuts."""

import argparse
import csv
import hashlib
from collections import defaultdict
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont
from scipy.ndimage import map_coordinates

from bench.dense import erase, proposals
from bench.dense_cases import Corpus

COLORS = ("#73d0fa", "#ffbc5f", "#60ebbc")
WIDTH = 324
PAD = 14


def selected(table):
    scores = defaultdict(dict)
    with Path(table).open() as f:
        for x in csv.DictReader(f):
            scores[x["scroll"], x["crop"]][x["method"]] = float(x["rmse"])
    keys = sorted(scores)
    gain = np.array([scores[k]["plate"] - scores[k]["joint"] for k in keys])
    choices = [gain.argmax(), abs(gain - np.median(gain)).argmin(), gain.argmin()]
    return [keys[i] for i in choices]


def font(n):
    try:
        return ImageFont.truetype("DejaVuSans.ttf", n)
    except OSError:
        try:
            return ImageFont.load_default(size=n)
        except TypeError:
            return ImageFont.load_default()


def intensity(ct, xyz):
    if (xyz < 0).any() or (xyz > np.array(ct.shape[::-1]) - 1).any():
        raise ValueError("Surface outside visible CT")
    return map_coordinates(ct, xyz[..., ::-1].transpose(2, 0, 1), order=1, output=np.float32)


def surface(ct, p):
    """Triangle interpolation on the 00 to 11 diagonal."""
    step = np.linspace(0, len(p) - 1, WIDTH)
    y, x = np.meshgrid(step, step, indexing="ij")
    i, j = [a.astype(int).clip(0, len(p) - 2) for a in (y, x)]
    u, v = (y - i)[..., None], (x - j)[..., None]
    loc = p[i, j] * (1 - np.maximum(u, v)) + p[i + 1, j + 1] * np.minimum(u, v)
    loc += p[i + 1, j] * np.maximum(0, u - v) + p[i, j + 1] * np.maximum(0, v - u)
    return intensity(ct, loc)


def contours(p, z):
    a, b, c, d = [x.reshape(-1, 3) for x in (p[:-1, :-1], p[:-1, 1:], p[1:, 1:], p[1:, :-1])]
    tri = np.concatenate([np.stack([a, b, c], 1), np.stack([a, c, d], 1)])
    endpoint = np.roll(tri, -1, axis=1)
    crossing = (tri[:, :, 2] > z) != (endpoint[:, :, 2] > z)
    h, t = tri[crossing], endpoint[crossing]
    xy = h[:, :2] + (t[:, :2] - h[:, :2]) * ((z - h[:, 2]) / (t[:, 2] - h[:, 2]))[:, None]
    return xy.reshape(-1, 2, 2)


def view(ct, origin, ref, mask, trial, name):
    surfaces = [p.astype(float) - origin for p in (ref, trial["plate"], trial["joint"])]
    # Select a place to inspect using only disagreement between the two proposals.
    gap = np.linalg.norm(surfaces[1] - surfaces[2], axis=2)
    cell = np.unravel_index(np.argmax(np.where(mask, gap, -1)), gap.shape)
    x, y, z = np.rint(surfaces[0][cell]).astype(int)
    # A common 81x81 physical window. Outside the available block is left dark.
    size = 81
    k = WIDTH // size
    start = np.array([x, y]) - size // 2
    yy, xx = np.indices((size, size))
    xx += start[0]
    yy += start[1]
    ok = (xx >= 0) & (xx < ct.shape[2]) & (yy >= 0) & (yy < ct.shape[1])
    section = np.zeros((size, size), dtype=float)
    section[ok] = ct[z, yy[ok], xx[ok]]
    samples = [surface(ct, p) for p in surfaces]
    lo, hi = np.percentile(
        np.concatenate([a.ravel() for a in samples] + [section[ok]]), [0.2, 99.8]
    )

    def gray(a):
        return Image.fromarray(
            np.clip(255 * (a - lo) / max(1.0, hi - lo), 0, 255).astype("u1")
        ).convert("RGB")

    transverse = gray(section).resize((WIDTH, WIDTH), Image.Resampling.NEAREST)
    canvas = Image.new("RGB", (3 * WIDTH + 4 * PAD, 2 * WIDTH + 138), "#101920")
    d = ImageDraw.Draw(canvas)
    d.text((PAD, 9), name, fill="white", font=font(19))
    d.text(
        (PAD, 81 + WIDTH),
        f"Native XY   /   z = {int(z + origin[2])}   /   81 x 81 voxels   /   shared gray range {lo:.1f} to {hi:.1f}",
        fill="#d0dbe0",
        font=font(15),
    )
    u = np.flatnonzero(mask.any(0))
    left, right = (u[[0, -1]] + np.array([-0.5, 0.5])) * (WIDTH - 1) / (len(ref) - 1)
    for i, (tag, p, r, color) in enumerate(
        zip(("ATLAS reference", "Biharmonic", "Scroll Layers"), surfaces, samples, COLORS)
    ):
        x0 = PAD + (WIDTH + PAD) * i
        d.text((x0, 39), tag, fill=color, font=font(17))
        top = gray(r)
        topdraw = ImageDraw.Draw(top)
        for corner in (left, right):
            for other in (left, right):
                dx = 6 if corner == left else -6
                dy = 6 if other == left else -6
                topdraw.line(
                    [(corner + dx, other), (corner, other), (corner, other + dy)],
                    fill=color,
                    width=2,
                )
        canvas.paste(top, (x0, 65))
        img = transverse.copy()
        drawer = ImageDraw.Draw(img)
        for edge in contours(p, z):
            line = (edge - start + 0.5) * k - 0.5
            drawer.line([tuple(a) for a in line], fill=color, width=2)
        canvas.paste(img, (x0, WIDTH + 121))
    return canvas


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("cohort", choices=("small", "large"))
    parser.add_argument("scores", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    size = 55 if args.cohort == "small" else 107
    picks = selected(args.scores)
    corpus = Corpus(args.cache, fetch=args.fetch)
    plan = [e for e in corpus.plan(size) if (e["scroll"], e["hash"]) in picks]
    if len(plan) != 3:
        raise ValueError("Expected three selected cases")
    args.destination.mkdir(parents=True, exist_ok=True)
    for item, start, end, ref in corpus.tiles(plan):
        n = picks.index((item["scroll"], item["hash"]))
        ct = corpus.block(item["scan"], start, end)
        gap = 33 if size == 55 else 77
        q, m = erase(ref, gap)
        trial = proposals(q, m, ct, start)
        name = f"{item['scroll']}    /    {gap} x {gap} gap    /    {item['hash']}"
        im = view(ct, start, ref, m, trial, name)
        path = args.destination / f"dense-{size}-{n + 1}.png"
        with path.open("xb") as f:
            im.save(f, "PNG", optimize=True)
        print(path.name, hashlib.sha256(path.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
