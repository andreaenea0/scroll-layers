"""Registered public volumes, surface checks and block-sorted sampling."""

import hashlib
import json
from pathlib import Path

import numpy as np

from recto.flow.volume import BUCKET, Volumes
from recto.winding.data import PLAN, read_xyz, sample, sha, source_file
from recto.winding.solver import bracket, inside


PH139 = dict(PLAN, volume="20250728140407", microns=9.362, shape=list(Volumes.shape))
PH1447 = json.loads(Path(__file__).with_name("1447.json").read_text(encoding="utf-8"))
SCANS = {139: PH139, 1447: PH1447}


class Scan(Volumes):
    def __init__(self, number, cache, online=False, m7=None, ct=None):
        super().__init__(cache, online=online, m7=m7, ct=ct)
        self.number = int(number)
        self.plan = SCANS[self.number]
        if self.plan["bucket"] != BUCKET:
            raise ValueError("Inconsistent source bucket")
        self.keys = {"raw": self.plan["scan"], "m7": self.plan["surface"]}
        self.shape = tuple(self.plan["shape"])
        self.pitch = self.plan["microns"]

    def path(self, index):
        return self.cache / self.plan["meshes"][str(index)]["mesh"]

    def grid(self, index):
        info = self.plan["meshes"][str(index)]
        for name in ("meta.json", "x.tif", "y.tif", "z.tif"):
            source_file(info["mesh"] + "/" + name, self.cache, self.online)
        folder = self.path(index)
        surface = read_xyz(folder)
        if list(surface.shape[:2]) != info["shape"] or sha(surface) != info["xyz_sha256"]:
            raise ValueError(f"Unexpected registered coordinates in {folder}")
        if not np.isfinite(surface).all() or int(inside(surface).sum()) != info["vertices"]:
            raise ValueError(f"Invalid coordinate mask in {folder}")
        meta = json.loads((folder / "meta.json").read_text(encoding="utf-8"))
        return surface, meta["scale"]


def scan(args):
    return Scan(args.scroll, args.fetch or args.offline, online=args.fetch is not None, m7=args.m7)


def sample_gap(f, data, missing, source="m7"):
    """Read each native profile in 1-voxel steps between the two known meshes."""
    length = 40 * (missing + 1)
    active = f["ok"] & (f["span"] > 4) & (f["span"] < length)
    p = f["Q"][active].astype(float)
    d = f["N"][active].astype(float)
    t = f["span"][active].astype(float)
    steps = np.arange(-6, length + 7, dtype=np.int32)
    values = np.zeros((len(t), len(steps)), np.float32)
    order = np.argsort(p[:, 2], kind="stable")
    for start in range(0, len(t), 32000):
        ix = order[start : start + 32000]
        rows, j = np.where(steps[None, :] < t[ix, None] + 6.5)
        y = ix[rows]
        pos = p[y] + d[y] * steps[j, None]
        values[y, j] = sample(data, source, pos)
    f["active"] = active
    f["signal"] = values.astype(np.float16).astype(np.float32)
    f["steps"] = steps
    return f


def measure(data, inner, outer, missing):
    if inner >= outer or missing not in (1, 3):
        raise ValueError("Expected increasing winding numbers and one or three missing sheets")
    lower, scale = data.grid(inner)
    upper, _ = data.grid(outer)
    f = sample_gap(bracket(lower, upper), data, missing)
    identity = dict(
        scroll=data.number,
        volume=data.plan["volume"],
        pitch_um=data.pitch,
        lower=[inner, sha(lower)],
        upper=[outer, sha(upper)],
        missing=missing,
        m7=data.keys["m7"],
        used_chunks=len(data.used.get("m7", set())),
        active_mask_sha256=hashlib.sha256(f["active"].tobytes()).hexdigest(),
        profiles_sha256=hashlib.sha256(f["signal"].astype("<f2").tobytes()).hexdigest(),
    )
    return f, scale, identity
