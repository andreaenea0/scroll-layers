"""Sample the six public HercuLabels canvases used for the sign test.

Only the evaluator knows the boxes and reference geometry. The CT-only
predictor receives 256-cubed uint8 arrays and the frozen reader.
"""

import hashlib
import io
import json
from pathlib import Path
import tempfile
import time
import urllib.request
import numpy as np
from scipy import ndimage as ndi
import tifffile

from .ink_cube import InkCube
from .ink_tiles import blocks, tent

REV = "28ad8b002915d8a24047deaa267b8fc5b3dbdda1"
BASE = f"https://huggingface.co/datasets/Dreamskid/herculabels/resolve/{REV}/"
FILES = [
    "letters/3d/8.64um/PHerc0306B/pherc0306b_demeij_w040/demeij-w040-letters-sure.letters.parquet",
    "letters/3d/8.64um/PHerc0306B/pherc0306b_warner_bodill/warner-bodill-papyrologist-tracing.letters.parquet",
    "letters/3d/8.64um/PHerc0343/pherc0343_nieuwlaar/chen-343-20261007000000.letters.parquet",
    "letters/3d/9.36um/PHerc0211/pherc0211_aranke/aranke-PHerc0211-crop1711-lines123-manual-20261028-1316-legacyuv20-v9.letters.parquet",
    "letters/3d/9.36um/PHerc0358/pherc0358_siteB_X5c/pommeret-PHerc0358_siteB_X5c.letters.parquet",
    "letters/3d/9.36um/PHerc0846A/pherc0846a_chen_prize_sheet/chen-20261119120000.letters.parquet",
]
VOLUMES = {
    "PHerc0211": "20250821151803-9.362um-1.2m-113keV-masked.zarr/0",
    "PHerc0306B": "20250521133212-8.640um-1.2m-116keV-masked.zarr/0",
    "PHerc0343": "20250521140437-8.640um-1.2m-116keV-masked.zarr/0",
    "PHerc0358": "20250821151737-9.362um-1.2m-113keV-masked.zarr/0",
    "PHerc0846A": "20250728152254-9.362um-1.2m-113keV-masked.zarr/0",
}
SIDES = (-1, 1, -1, -1, -1, -1)
COUNTS = (2, 9, 6, 11, 10, 14)
MAX_SIDE = 128
OFFSETS = (0, -12, 12)


def item(root, key, fetch, expected=None):
    if key.startswith("/") or ".." in key.split("/"):
        raise ValueError("Check dataset key")
    path = Path(root) / "labels" / key
    if not path.is_file():
        if not fetch:
            raise FileNotFoundError(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        for wait in (0, 3, 8, 18, 32):
            if wait:
                time.sleep(wait)
            try:
                with urllib.request.urlopen(BASE + key, timeout=60) as f:
                    data = f.read(70000001)
                if len(data) > 70000000:
                    raise ValueError("Check file size")
                if expected and hashlib.sha256(data).hexdigest() != expected:
                    raise ValueError("Check checksum")
                with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as handle:
                    handle.write(data)
                Path(handle.name).replace(path)
                break
            except OSError:
                if wait == 32:
                    raise
    raw = path.read_bytes()
    if expected and hashlib.sha256(raw).hexdigest() != expected:
        raise ValueError("Check dataset file")
    return raw


def unit(d):
    return d / np.maximum(np.linalg.norm(d, axis=-1, keepdims=True), 1e-12)


def lookup(grid, yx):
    return np.stack(
        [
            ndi.map_coordinates(a, yx.T, order=1, mode="constant", cval=np.nan)
            for a in grid.transpose(2, 0, 1)
        ],
        axis=1,
    )


def box_grid(box):
    a, b = np.reshape(box, (2, 2))
    n = b - a
    if np.min(n) < 1:
        raise ValueError("Empty box")
    shape = np.maximum(1, np.rint(n * MAX_SIDE / n.max()).astype(int))
    yx = a + (np.indices(shape).reshape(2, -1).T + 0.5) * n / shape - 0.5
    return tuple(shape), yx


class Canvas:
    def __init__(self, root, number, fetch=False):
        import pyarrow.parquet as pq

        if not 1 <= number <= len(FILES):
            raise ValueError("Use canvas numbers 1 to 6")
        self.number = number
        self.root = root
        self.fetch = fetch
        path = FILES[number - 1]
        cols = ["box_yx", "certainty", "candidates", "prize_3d", "box_origin", "letter"]
        rows = pq.read_table(
            io.BytesIO(item(root, path, fetch)), columns=cols, use_threads=False
        ).to_pylist()
        self.rows = [r for r in rows if r["certainty"] == "sure" and len(r["candidates"]) == 1]
        if len(self.rows) != COUNTS[number - 1]:
            raise ValueError("Unexpected sign count")
        prefix = "2d/" + path.split("/", 2)[-1].removesuffix(".letters.parquet") + "/"
        self.figures = "pictures/" + "/".join(prefix.rstrip("/").split("/")[-2:]) + "/"
        self.meta = json.loads(item(root, self.figures + "canvas.json", fetch))
        rec = json.loads(item(root, prefix + "record.json", fetch))
        self.shape = tuple(rec["canvas_shape"])
        self.scroll = path.split("/")[3]
        self.ct = self.scroll + "/volumes/" + VOLUMES[self.scroll]

        def grid_file(k):
            key = "surface/" + k
            return item(root, prefix + key, fetch, rec["files"][key])

        self.scale = np.array(json.loads(grid_file("meta.json"))["scale"])
        g = np.stack(
            [tifffile.imread(io.BytesIO(grid_file(k + ".tif"))) for k in "zyx"], -1
        ).astype(float)
        valid = np.isfinite(g).all(-1) & (g >= 0).all(-1) & (g > 0).any(-1)
        n = unit(np.cross(np.gradient(g, axis=0), np.gradient(g, axis=1)))
        usable = ndi.binary_erosion(valid, border_value=1)
        g[~usable] = np.nan
        n[~usable] = np.nan
        self.grid = g
        self.normal = SIDES[number - 1] * n
        self.samples = []
        for r in self.rows:
            sz, grid = box_grid(r["box_yx"])
            p, d, ok = self.points(grid)
            self.samples.append(dict(sz=sz, grid=grid, p=p, d=d, ok=ok))

    def points(self, yx):
        p = lookup(self.grid, yx * self.scale)
        n = lookup(self.normal, yx * self.scale)
        ok = np.isfinite(p).all(1) & np.isfinite(n).all(1) & (np.linalg.norm(n, axis=1) > 0.75)
        return p, unit(n), ok

    def queries(self):
        p = np.concatenate([s["p"][s["ok"]] for s in self.samples])
        n = np.concatenate([s["d"][s["ok"]] for s in self.samples])
        return np.concatenate([p + a * n for a in OFFSETS])

    def orient(self, image):
        if self.meta["mirrored_for_display"]:
            image = image[:, ::-1]
        if self.meta["flipped_top_bottom_for_display"]:
            image = image[::-1]
        return np.ascontiguousarray(image)

    def maps(self, scores):
        """Map one score per supported sample back into the sign boxes."""
        if len(scores) != sum(s["ok"].sum() for s in self.samples):
            raise ValueError("Sample count")
        out = []
        a = 0
        for s in self.samples:
            b = a + s["ok"].sum()
            v = np.full(len(s["ok"]), np.nan)
            v[s["ok"]] = scores[a:b]
            out.append(self.orient(v.reshape(s["sz"])))
            a = b
        return out

    def published(self):
        """The library picture is already in display orientation."""
        from PIL import Image

        (zone,) = self.meta["zones"]
        raw = item(self.root, self.figures + zone["layers"]["reading"], self.fetch)
        img = np.asarray(Image.open(io.BytesIO(raw)).convert("L"), dtype="f4")
        if img.shape != tuple(zone["shape"]):
            raise ValueError("Check reading layer")
        dy, dx = self.shape
        images = []
        for s in self.samples:
            yx = s["grid"].copy()
            if self.meta["mirrored_for_display"]:
                yx[:, 1] = dx - 1 - yx[:, 1]
            if self.meta["flipped_top_bottom_for_display"]:
                yx[:, 0] = dy - 1 - yx[:, 0]
            rc = (yx - zone["box_canvas_yx"][:2] + 0.5) / zone["step_canvas_px"] - 0.5
            v = ndi.map_coordinates(img, rc.T, order=1, mode="constant", cval=np.nan)
            if not np.isfinite(v).all():
                raise ValueError("Box outside published map")
            images.append(self.orient(v.reshape(s["sz"])))
        return images


def cube_values(raw, read, q):
    field = InkCube(raw, None, read)
    scores = field.at(q)
    return scores, field.calls


def combine(q, tiles, score):
    num = np.zeros(len(q))
    den = np.zeros(len(q))
    for k, (start, index) in enumerate(tiles):
        value = score(k, start, index)
        w = tent(q[index] - start)
        num[index] += w * value
        den[index] += w
    if np.min(den) <= 0:
        raise ValueError("Incomplete crop grid")
    return (num / den).astype("f4").reshape(len(OFFSETS), -1)
