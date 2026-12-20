"""Render real CT on saved surfaces and their intersections with two XY planes.

Images share the same 8-bit window. Missing surface regions are hatched.
Every intersection is clipped to the selected CT section. The reference
and methods have their own columns and receive the same display transform.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import re

import numpy as np
from PIL import Image, ImageDraw, ImageFont
from scipy import ndimage as ndi

from scroll_layers.volume import PublicScan, _request
from scroll_layers._geometry import quadrilaterals
from .metric import _faces
from . import sources


ORDER = ("ATLAS reference", "Villa 0.50", "CT accept", "Scroll Layers")
COLORS = ("#99e3f9", "#ffc874", "#d0baff", "#57f2c5")
WIDTH, HEIGHT = 360, 240
XY_HEIGHT = 164
LOW, HIGH = 36, 178


class Blocks:
    """Trilinear native sampling. Load only intersected blocks."""

    def __init__(self, scan, memory):
        self.scan = scan
        self.memory = memory
        self.blocks = {}

    def _read(self, key):
        p = self.scan._path(key)
        if p.is_file() or not self.memory:
            self.scan._ensure(key)
            return np.fromfile(p, np.uint8).reshape((128,)*3)
        if not self.scan.fetch:
            raise FileNotFoundError(f"Missing CT block at {p}")
        data = _request(self.scan.base+"/"+"/".join(map(str, key)), 128**3, allow_empty=True)
        if data is None:
            data = bytes(128**3)
        if len(data) != 128**3:
            raise ValueError(f"Incomplete block at {key}")
        return np.frombuffer(data, np.uint8).reshape((128,)*3)

    def sample(self, xyz):
        pts = np.asarray(xyz, float).reshape(-1, 3)[:, ::-1]
        if (not np.isfinite(pts).all() or (pts < 0.).any()
                or (pts >= np.array(self.scan.shape)-1.).any()):
            raise ValueError("Selected CT coordinates outside volume")
        ijk = np.floor(pts).astype(int)
        frac = pts-ijk
        result = np.zeros(len(pts))
        for corner in np.ndindex(2, 2, 2):
            weights = np.where(corner, frac, 1.-frac).prod(axis=1)
            ids = np.flatnonzero(weights > 0)
            if not len(ids):
                continue
            p = ijk[ids]+corner
            keys = np.ravel_multi_index((p//128).T, np.ceil(np.array(self.scan.shape)/128).astype(int))
            _, first, groups = np.unique(keys, return_index=True, return_inverse=True)
            selected = [tuple(k) for k in (p[first]//128).tolist()]
            missing = [k for k in selected if k not in self.blocks]
            if len(missing)+len(self.blocks) > 256:
                raise ValueError("Display region too large")
            if missing:
                with ThreadPoolExecutor(self.scan.workers) as pool:
                    self.blocks.update(zip(missing, pool.map(self._read, missing)))
            for index, key in enumerate(selected):
                subset = np.flatnonzero(groups == index)
                source = self.blocks[key][tuple((p[subset] % 128).T)]
                dest = ids[subset]
                result[dest] += weights[dest]*source
        return result.reshape(xyz.shape[:-1])


def grey(values):
    return np.rint(((values-LOW)*(255./(HIGH-LOW))).clip(0, 255)).astype(np.uint8)


def unroll(grid, CT):
    """Sample the central surface without projecting, sharpening or filling."""
    y, x = np.indices((HEIGHT, WIDTH))
    coords = [(y+.5)/20., (x+.5)/10.]
    valid = (grid >= 0).all(2)
    kept = quadrilaterals(valid)[y//20, x//10]
    plane = np.where((y+x) % 12 < 2, 40, 28).astype(np.uint8)
    if kept.any():
        q = np.stack([ndi.map_coordinates(channel, coords, order=1, prefilter=False)
                      for channel in grid.transpose(2, 0, 1)], axis=-1)
        plane[kept] = grey(CT.sample(q[kept]))
    return Image.fromarray(plane).convert("RGB")


def section(grid, z):
    """Intersect the two triangles of each valid cell with the horizontal plane."""
    faces = _faces(grid, *np.nonzero(quadrilaterals((grid >= 0.).all(2))))
    tri = faces[:, [[0, 1, 3], [0, 2, 3]]].reshape(-1, 3, 3)
    d = tri[:, :, 2]-float(z)
    keep = (d.min(1) <= 0.) & (d.max(1) > 0.)
    tri, d = tri[keep], d[keep]
    above = d > 0
    i, j = np.nonzero(above != np.roll(above, -1, axis=1))
    u = (j+1) % 3
    t = d[i, j] / (d[i, j]-d[i, u])
    points = tri[i, j, :2]+t[:, None]*(tri[i, u, :2]-tri[i, j, :2])
    return points.reshape(-1, 2, 2)


def xy_crop(CT, point, width=WIDTH, height=XY_HEIGHT):
    x, y, z = np.rint(point).astype(int)
    start = np.array([x-width//2, y-height//2])
    rows, cols = np.indices((height, width))
    xyz = np.stack((cols+start[0], rows+start[1], np.full_like(rows, z)), axis=2)
    return Image.fromarray(grey(CT.sample(xyz))).convert("RGB"), start, z


def overlay(raw, start, z, grid, color):
    # Anti-alias only the vector overlay, leaving the CT intensities intact.
    layer = Image.new("RGBA", (raw.width*3, raw.height*3))
    draw = ImageDraw.Draw(layer)
    segments = (section(grid, z)-start+.5)*3.
    for p, q in segments:
        draw.line((*p, *q), fill=(7, 16, 25, 197), width=10)
    for p, q in segments:
        draw.line((*p, *q), fill=color, width=5)
    layer = layer.resize(raw.size, Image.Resampling.LANCZOS)
    panel = raw.copy()
    panel.paste(layer, (0, 0), layer)
    return panel


def font(size, bold=False):
    family = "DejaVuSans-Bold.ttf" if bold else "DejaVuSans.ttf"
    try:
        return ImageFont.truetype(family, size)
    except OSError:
        return ImageFont.load_default(size)


def render(doc, CT):
    grids = {name: np.asarray(doc["grids"][name], dtype=float)
             for name in ORDER if name in doc["grids"]}
    if any(v.shape != (13, 37, 3) or not np.isfinite(v).all() for v in grids.values()):
        raise ValueError("Expected finite 13 by 37 display grids")
    reference = grids[ORDER[0]]
    points = reference[(4, 8), (12, 24)]
    if (points < 0.).any():
        raise ValueError("Unavailable reference points for the XY sections")
    planes = [xy_crop(CT, p) for p in points]
    paper, ink, mid = "#111921", "#fafbff", "#bfcbd4"
    pitch = WIDTH+14
    w = 36+pitch*len(grids)
    image = Image.new("RGB", (w, 520+2*XY_HEIGHT), paper)
    draw = ImageDraw.Draw(image)

    def text(x, y, string, size=15, color=ink, bold=False):
        draw.text((x, y), string, fill=color, font=font(size, bold))

    prefix, coords = doc["id"].split("-", 1)
    voxel = re.search(r"-(\d+(?:\.\d+)?)um-", doc["acquisition"])
    scale = f"{voxel[1]} µm" if voxel else "native resolution"
    text(24, 16, prefix+"   /   "+coords, 23, bold=True)
    text(24, 53, f"Native CT  ·  {scale} per voxel  ·  fixed intensity window {LOW}–{HIGH}", 15, mid)
    text(24, 149, "Surface CT   /   growth downward   ·   hatching marks missing faces", 15, mid)
    for row, (_, start, z) in enumerate(planes):
        text(24, 435+row*(XY_HEIGHT+44), f"XY   /   Z {z}   ·   X {start[0]}–{start[0]+WIDTH-1}"
             f"   ·   Y {start[1]}–{start[1]+XY_HEIGHT-1}", 15, mid)
    for col, (name, grid) in enumerate(grids.items()):
        x = 24+pitch*col
        color = COLORS[ORDER.index(name)]
        text(x, 86, name, 19, color, True)
        if name in doc["metrics"]:
            r = doc["metrics"][name]
            covered = r["coverage"]*100.
            count = r["predicted"]
            status = f"{r['off']}/{count} distant" if count else "no central faces"
            desc = f"{covered:.1f}% covered   ·   {status}"
        else:
            desc = "Published grid sampled at display pitch"
        text(x, 116, desc, 14)
        image.paste(unroll(grid, CT), (x, 180))
        for row, (raw, start, z) in enumerate(planes):
            image.paste(overlay(raw, start, z, grid, color), (x, 462+row*(XY_HEIGHT+44)))
    return image


def main(argv=None):
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("geometry", type=Path)
    cli.add_argument("--out", type=Path, required=True)
    cli.add_argument("--cache", type=Path, required=True)
    cli.add_argument("--fetch", action="store_true")
    cli.add_argument("--memory", action="store_true", help="keep downloaded blocks in RAM")
    cli.add_argument("--workers", type=int, default=4)
    args = cli.parse_args(argv)
    doc = json.loads(args.geometry.read_bytes())
    url = sources._volume(doc["acquisition"], sources._scroll(doc["id"]))
    scan = PublicScan(url, args.cache, fetch=args.fetch, workers=args.workers)
    CT = Blocks(scan, args.memory)
    image = render(doc, CT)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    image.save(args.out, optimize=True)
    print(doc["id"], image.size, "blocks", len(CT.blocks))


if __name__ == "__main__":
    main()
