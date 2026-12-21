"""Queue disjoint review windows on a pair of opposed ink predictions."""

import argparse
import csv
import json
from pathlib import Path
import uuid
import numpy as np
from scipy import ndimage as ndi


def bounds(x, shape):
    b = np.asarray(x, dtype=float).reshape(-1, 4)
    if (
        not np.isfinite(b).all()
        or (b[:, :2] < 0).any()
        or (b[:, 2:] > shape).any()
        or (b[:, 2:] <= b[:, :2]).any()
    ):
        raise ValueError("Check guide coordinates [y0,x0,y1,x1]")
    return b


def pad(a, factor):
    h, w = a.shape
    return np.pad(a, [(0, -h % factor), (0, -w % factor)])


def down(a, factor):
    z = pad(a, factor)
    return z.reshape(z.shape[0] // factor, factor, z.shape[1] // factor, factor).mean(
        (1, 3), dtype="f"
    )


def locate(boxes):
    """Translate a few visited boxes into a weak page-spacing prior."""
    center = (boxes[:, 2:] + boxes[:, :2]) * 0.5
    h, w = np.median(boxes[:, 2:] - boxes[:, :2], axis=0)
    dy, dx = np.abs(center[:, None] - center[None, :]).transpose(2, 0, 1)
    pitch = np.arange(1.15, 2.1, 0.015) * h
    pairs = (dy > 0.85 * h) & (dy < 2.5 * h)
    fit = np.exp(-0.5 * ((dy[pairs, None] - pitch) / (0.17 * h)) ** 2)
    weight = np.exp(-0.5 * (dx[pairs] / (3 * w)) ** 2)
    freq = weight @ fit + 0.5 * np.exp(-0.5 * ((pitch / h - 1.6) / 0.28) ** 2)
    return h, w, float(pitch[np.argmax(freq)])


class Page:
    """Inputs use uint8, in the same full-resolution canvas frame."""

    def __init__(self, a, b, valid, boxes, side=384):
        if (
            a.shape != b.shape
            or a.ndim != 2
            or valid.shape != a.shape
            or a.dtype != np.uint8
            or b.dtype != np.uint8
        ):
            raise ValueError("Two aligned uint8 images and a matching mask required")
        self.shape = a.shape
        self.side = side
        if side < 64 or side % 16 or side > min(self.shape):
            raise ValueError("Use side in multiples of 16, at least 64, within the canvas")
        self.boxes = bounds(boxes, self.shape)
        known = np.zeros(self.shape, bool)
        for y, x, p, q in self.boxes:
            known[int(y) : int(np.ceil(p)), int(x) : int(np.ceil(q))] = True
        valid = valid.astype(bool)
        self.mask = valid & ~known
        self.area = int(self.mask.sum())
        if self.area < side * side:
            raise ValueError("Too little area left to search")
        marker = known & valid
        if not marker.any():
            marker = valid.astype(bool)
        self.flip = bool(a[marker].mean() < b[marker].mean())
        if self.flip:
            a, b = b, a
        factor = 8
        self.factor = factor
        self.raw = down(a * self.mask, factor) / 255.0
        self.reverse = down(b * self.mask, factor) / 255.0
        self.avail = down(self.mask, factor)
        margin = side // 2
        y = np.arange(margin, a.shape[0] - margin + 1, 32, dtype=int)
        x = np.arange(margin, a.shape[1] - margin + 1, 32, dtype=int)
        self.centers = np.stack(np.meshgrid(y, x, indexing="ij"), axis=-1).reshape(-1, 2)
        ok = self.mask[tuple(self.centers.T)] & (self.mean(self.avail) >= 0.50)
        self.centers = self.centers[ok]
        if not len(self.centers):
            raise ValueError("No valid review windows")
        cy, cx = self.centers.T
        self.near = np.zeros(len(cy))
        self.rows = np.zeros(len(cy))
        if len(boxes):
            h, w, pitch = locate(self.boxes)
            for y, x, p, q in self.boxes:
                v, u = cy - (y + p) * 0.5, cx - (x + q) * 0.5
                d = (abs(v) - (p - y) * 0.5).clip(0) ** 2 + (abs(u) - (q - x) * 0.5).clip(0) ** 2
                self.near = np.maximum(self.near, 1 / (1 + d / self.side**2))
                gap = v - pitch * np.rint(v / pitch)
                tilt = (0.20 * h) ** 2 + (0.085 * u) ** 2 + (0.08 * v) ** 2
                strength = np.exp(
                    -0.5 * ((gap * gap) / tilt + (v / (3 * pitch)) ** 2 + (u / (3 * w)) ** 2)
                )
                self.rows = np.maximum(self.rows, strength)

    def mean(self, image):
        integral = np.pad(np.cumsum(np.cumsum(image, 0, dtype="f8"), 1), [(1, 0), (1, 0)])
        r = self.side // (2 * self.factor)
        y, x = self.centers.T // self.factor
        return (
            integral[y + r, x + r]
            - integral[y - r, x + r]
            - integral[y + r, x - r]
            + integral[y - r, x - r]
        ) / (4 * r * r)

    def central(self, img, fraction):
        y, x = self.centers.T / self.factor - 0.5
        smooth = ndi.gaussian_filter(img, sigma=fraction * self.side / self.factor, mode="constant")
        return ndi.map_coordinates(smooth, [y, x], order=1)

    def focus(self):
        """Suppress two-sided responses and favor multiple distinct patches of ink."""
        a, b, v = self.raw, self.reverse, self.avail
        ink = np.maximum(0, a - 0.75 * b)
        ink = ink * (a / (a + 0.15))
        # Cap local density so the center of a large saturated stain cannot dominate.
        sigma = 0.065 * self.side / self.factor
        cap = 1 - np.exp(-ndi.gaussian_filter(ink, sigma) / 0.32)
        cap *= v
        # A gap between strokes can be closer to a letter center than the darkest pixel.
        signal = 0.55 * self.central(cap, 0.27) + 0.45 * self.mean(cap)
        noise = self.mean(np.minimum(a, b))
        return signal * (1 + 0.40 * self.rows + 0.10 * self.near) / (1 + 3.0 * noise)

    def rank(self, scores, limit):
        score = np.asarray(scores)
        if score.shape != (len(self.centers),) or not np.isfinite(score).all():
            raise ValueError("Missing or invalid scores")
        choices = np.argsort(-score, kind="stable")
        selected = []
        while len(choices) and len(selected) < limit:
            i = choices[0]
            selected.append(int(i))
            sep = np.max(np.abs(self.centers[choices] - self.centers[i]), axis=1)
            choices = choices[sep >= self.side]
        return self.centers[selected], score[selected]


def write_queue(output, centers, values, side, patch=None):
    output.mkdir(exist_ok=False, parents=True)
    marks = {}
    xyz = None if patch is None else patch.xyz_at(centers)
    if xyz is not None and (not np.isfinite(xyz).all() or (xyz < 0).any()):
        raise ValueError("Check surface correspondence")
    with (output / "visits.csv").open("x", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            ["rank", "score", "y0", "x0", "y1", "x1"]
            + ([] if xyz is None else ["scan_x", "scan_y", "scan_z"])
        )
        for i, (p, value) in enumerate(zip(centers, values, strict=True)):
            pos = [] if xyz is None else xyz[i].tolist()
            writer.writerow(
                [i + 1, round(float(value), 8), *(p - side // 2), *(p + side // 2), *pos]
            )
            if pos:
                marks[str(i + 1)] = dict(p=pos, creation_time=0, wind_a=None)
    if marks:
        collection = dict(
            uuid=str(uuid.uuid4()),
            name="Scout review windows",
            points=marks,
            color=[1.0, 0.58, 0.08],
            metadata=dict(winding_is_absolute=False),
        )
        result = dict(vc_pointcollections_json_version="1", collections={"1": collection})
        (output / "visits.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


def maps(path):
    with np.load(path, allow_pickle=False) as data:
        return data["forward"], data["reverse"], data["valid"].astype(bool)


def focus_arguments(centers, side, patch):
    """One list of X,Y,W,H integer window arguments in the unflipped mesh frame."""
    if patch is None or max(abs(patch.sx - 0.05), abs(patch.sy - 0.05)) > 1.0e-8 or side > 1536:
        raise ValueError("Rapido Focus requires 20 pixels per mesh cell and sides <= 1536")
    lines = []
    for y, x in centers:
        left, top = int(x) - side // 2, int(y) - side // 2
        if left < 0 or top < 0 or left + side > patch.shape[1] or top + side > patch.shape[0]:
            raise ValueError("Window clipped by boundary")
        lines.append(f"--window {left} {top} {side} {side}")
    return lines


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("maps", type=Path, help="NPZ, uint8 forward and reverse, Boolean valid")
    p.add_argument("output", type=Path)
    p.add_argument("--visited", type=Path, help="Half-open Y0,X0,Y1,X1 boxes, no header")
    p.add_argument(
        "--surface", type=Path, help="Optional aligned TIFXYZ to also export VC3D points"
    )
    p.add_argument("--side", type=int, default=384)
    p.add_argument("--limit", type=int, default=20)
    p.add_argument(
        "--focus",
        action="store_true",
        help="Also emit window arguments for Rapido Focus at 20 pixels per mesh cell",
    )
    a = p.parse_args()
    if a.limit < 1:
        p.error("Supply positive limit")
    boxes = np.loadtxt(a.visited, delimiter=",", ndmin=2) if a.visited else []
    page = Page(*maps(a.maps), boxes, a.side)
    pts, values = page.rank(page.focus(), a.limit)
    patch = None
    if a.surface:
        from .folio_volume import Patch

        patch = Patch(a.surface, [0.0, 0.0])
        if page.shape != patch.shape:
            raise ValueError("Check scale and orientation")
        if any(patch.geometry((y, x, 1, 1)) is None for y, x in pts):
            raise ValueError("Center outside valid mesh. Check alignment and input mask")
    options = focus_arguments(pts, a.side, patch) if a.focus else []
    write_queue(a.output, pts, values, a.side, patch)
    if a.focus:
        with (a.output / "focus.txt").open("x") as stream:
            for line in options:
                print(line, file=stream)
    print(
        json.dumps(
            dict(windows=len(pts), remaining_pixels=page.area, reverse_was_stronger=page.flip)
        )
    )


if __name__ == "__main__":
    main()
