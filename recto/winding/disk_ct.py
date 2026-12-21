"""Sample a 17-plane raw CT stack on a masked tangent disk, in Reader V4 depth order."""

import json
import re

import numpy as np

from recto.flow.volume import Volumes

from .anchor import flatfield, layers
from .solver import frame

RAW = {
    "PHerc0500P2": "PHerc0500P2/volumes/20250820143440-9.362um-1.2m-113keV-masked.zarr/0",
    "PHerc0841": "PHerc0841/volumes/20250821151531-9.366um-1.2m-113keV-masked.zarr/0",
    "PHerc0814": "PHerc0814/volumes/20250804134230-9.362um-1.2m-113keV-masked.zarr/0",
    "PHerc0139": "PHerc0139/volumes/20250728140407-9.362um-1.2m-113keV-masked.zarr/0",
    "PHerc1447": "PHerc1447/volumes/20250521151220-8.640um-1.2m-116keV-masked.zarr/0",
}


def volume(name, acquisition, cache, online, key=None):
    raw = RAW.get(name) if key is None else key
    if (
        not raw
        or not re.fullmatch(r"PHerc[A-Za-z0-9]+/volumes/\d{14}-[a-zA-Z0-9.-]+-masked\.zarr/0", raw)
        or not raw.startswith(name + "/volumes/" + acquisition + "-")
    ):
        raise ValueError("Check masked level-zero raw CT key and acquisition")
    v = Volumes(cache, online=online)
    v.keys = {"raw": raw[:-2]}
    v.shape = tuple(json.loads(v.read("raw", ".zarray"))["shape"])
    v.validate("raw")
    return v


def surface(mesh, seed, axes, shape):
    """Both methods get identical pixel coordinates. Split each quad on the same diagonal."""
    step = 240 / (mesh.shape[0] - 1)
    if mesh.shape not in ((61, 61, 3), (121, 121, 3)):
        raise ValueError("Expected diameter 240 and pitch two or four")
    r, c = np.indices((384, 384), dtype="f8")
    a, b = (r - 191.5 + 120) / step, (c - 191.5 + 120) / step
    i, j = np.floor(a).astype(int), np.floor(b).astype(int)
    ok = (i >= 0) & (i < len(mesh) - 1) & (j >= 0) & (j < len(mesh) - 1)
    i, j = i.clip(0, len(mesh) - 2), j.clip(0, len(mesh) - 2)
    tl, tr, bl, br = mesh[i, j], mesh[i, j + 1], mesh[i + 1, j], mesh[i + 1, j + 1]
    for v in (tl, tr, bl, br):
        ok &= (v >= 0).all(-1) & np.isfinite(v).all(-1)
    dy, dx = (a - i)[..., None], (b - j)[..., None]
    p = (
        (1 - np.maximum(dx, dy)) * tl
        + np.maximum(dx - dy, 0) * tr
        + np.maximum(dy - dx, 0) * bl
        + np.minimum(dx, dy) * br
    )
    p[~ok] = 0
    if not ok.any():
        return p, np.zeros_like(p), ok
    n = frame(p, ok, 2)
    ok &= np.linalg.norm(n, axis=-1) > 0.99
    outward = axes[2].copy()
    if outward[:2] @ (seed[:2] - 0.5 * np.array(shape)[[2, 1]]) < 0:
        outward = -outward
    n = np.where((n @ outward < 0)[..., None], -n, n)
    smooth, m = flatfield(p, n, ok)
    guard = (smooth > 10).all(-1) & (smooth < np.asarray(shape)[::-1] - 12).all(-1)
    return smooth, m, ok & guard


def render(v, mesh, seed, axes):
    p, n, ok = surface(mesh, seed, axes, v.shape)
    stack = layers(v, p, n, ok)
    return stack, ok, p, n


def save(folder, out):
    stack, ok, p, n = out
    np.save(folder / "layers.npy", stack, allow_pickle=False)
    np.save(folder / "valid.npy", ok, allow_pickle=False)
    np.savez_compressed(
        folder / "sampling.npz",
        positions=np.where(ok[..., None], p, -1),
        normals=np.where(ok[..., None], n, 0),
    )
