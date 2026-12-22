# SPDX-License-Identifier: MIT
"""Verified inputs for David de Meij's public PHerc. 846B WSM v3 release."""
import hashlib
import json
from pathlib import Path
import urllib.request
import numpy as np
import tifffile

from .ink_signs import lookup
from .patch_marks import marks

REV = "537e19ab9586906bb44f9ac8c700082f15c91a6b"
SOURCE = "https://raw.githubusercontent.com/daviddemeij/pherc0846b-wsmv3-herculabels/" + REV + "/"
FILES = {
    "2d/9.36um/PHerc0846B/pherc0846b_wsmv3_hand/pherc0846b-koenders-b03-wsmv3/ink.png": "957b3b7e77a10f10ad76c4c7cd35fa6babab78bd31d60544a3c8a9e204125582",
    "2d/9.36um/PHerc0846B/pherc0846b_wsmv3_hand/pherc0846b-koenders-b03-wsmv3/surface/meta.json": "4a69187578a2cc529e1c21b6c9ab6146d44467bf72a6577b275077215e679fb3",
    "2d/9.36um/PHerc0846B/pherc0846b_wsmv3_hand/pherc0846b-koenders-b03-wsmv3/surface/x.tif": "354ee31dadb79971c05b443d8e2f35e0bb8bd22d5f05a246dd395d3bae5a820e",
    "2d/9.36um/PHerc0846B/pherc0846b_wsmv3_hand/pherc0846b-koenders-b03-wsmv3/surface/y.tif": "12f7157965bbeee1dd7abb47ea4c51eab9a555482afe8e9d99da17dbc62d82fb",
    "2d/9.36um/PHerc0846B/pherc0846b_wsmv3_hand/pherc0846b-koenders-b03-wsmv3/surface/z.tif": "42fabe35c92a5958dd4bc7d23ae58c9920f8af7cb1e045dbace5c3006a6a7a10",
    "boxes.json": "4573ccb46d22140e67bb8ad8c0c27524c08149dc049da7dcf4b696bf8434ab68"
}
VOL = "20250804142305-9.362um-1.2m-113keV-masked.zarr/0"


def data(root, fetch=False):
    paths = {}
    for key, sha in FILES.items():
        name = key.rsplit("/", 1)[-1]
        path = Path(root) / name
        if not path.is_file() and fetch:
            with urllib.request.urlopen(SOURCE + key, timeout=70) as stream:
                raw = stream.read(20_000_001)
            if hashlib.sha256(raw).hexdigest() != sha:
                raise ValueError(f"Unexpected data for {name}")
            path.parent.mkdir(parents=True, exist_ok=True)
            with path.open("xb") as f:
                f.write(raw)
        if hashlib.sha256(path.read_bytes()).hexdigest() != sha:
            raise ValueError(f"Check {path}")
        paths[name] = path
    return paths


class Page:
    scroll = "PHerc0846B"
    meta = dict(flipped_top_bottom_for_display=False, mirrored_for_display=False)

    def __init__(self, source, fetch=False):
        self.paths = data(source, fetch)
        self.rows = [r for r in json.loads(self.paths["boxes.json"].read_bytes())
                     if r["certainty"] == "sure"]
        self.scale = np.asarray(json.loads(self.paths["meta.json"].read_bytes())["scale"])
        self.grid = np.stack([tifffile.imread(self.paths[k + ".tif"]) for k in "zyx"], -1).astype(float)
        if len(self.rows) != 47 or self.grid.shape != (1101, 967, 3):
            raise ValueError("Check sign set")

    def points(self, yx):
        p = lookup(self.grid, yx*self.scale).astype(float)
        return p, None, (np.isfinite(p).all(1) & (p >= 0).all(1))

    def export(self, out):
        record = marks(self)
        rounded = np.rint([r["center"] for r in record["marks"]]).astype(int)
        with (out / "oriented.json").open("x") as stream:
            json.dump(record, stream, allow_nan=False)
        with (out / "points.json").open("x") as stream:
            json.dump(rounded.tolist(), stream)


def prepare():
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    page = Page(args.source, args.fetch)
    args.output.mkdir(parents=True, exist_ok=False)
    page.export(args.output)


if __name__ == "__main__":
    prepare()
