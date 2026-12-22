# SPDX-License-Identifier: MIT
"""Render every editable Ink Hunt sheet and reread it with Reader V4.

Inference takes only the original crop and a TIFXYZ grid. The grids and their
holes are preserved. Maps use two sample intervals per
grid edge. A map pixel at (2r, 2c) belongs to vertex (r, c).
"""
import contextlib
import hashlib
import io
import json
from pathlib import Path
import urllib.request

import numpy as np
from scipy import ndimage as ndi
import tifffile

URL = "https://huggingface.co/domenicor046/reader-v4/resolve/56c942feb458384fc0c7848934f67f3c6d393aaf/reader-v4.pth"
DIGEST = "d3bf96b910916d0a9653aaaf11d6033cbc17b3db32c0130a56084917fab8fecb"


def v4(path, fetch=False, threads=2):
    """Use the public Domenico Russo Reader V4 checkpoint on CPU."""
    import torch
    from vesuvius.ink_detection.config import InkConfig
    from vesuvius.ink_detection.inference.inference_runtime import TargetModel
    from vesuvius.ink_detection.models.model import make_model

    if threads < 1:
        raise ValueError("Positive CPU thread count required")
    torch.set_num_threads(threads)
    path = Path(path)
    if not path.is_file() and fetch:
        with urllib.request.urlopen(URL, timeout=100) as f:
            data = f.read(138383308)
    else:
        data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != DIGEST:
        raise ValueError("Reader V4 checksum mismatch")
    if not path.is_file():
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("xb") as f:
            f.write(data)
    state = torch.load(io.BytesIO(data), map_location="cpu", weights_only=True)
    config = InkConfig.from_mapping({k: v for k, v in state["config"].items() if k != "loss"})
    with contextlib.redirect_stdout(io.StringIO()):
        net = make_model(config)
    net.load_state_dict(state["model"], strict=True)
    model = TargetModel(
        net.eval(), input_pad_depth_to=getattr(config.model, "input_pad_depth_to", None)
    ).eval()

    def apply(block, valid):
        # Robust normalization on valid positions alone. Keep padding at zero.
        out = np.zeros(valid.shape, "f4")
        if not valid.any():
            return out
        x = block[valid].astype(float)
        x = np.clip(x, *np.percentile(x, [1, 99]))
        med = np.median(x)
        mad = np.median(np.abs(x - med))
        if mad <= 0:
            return out
        z = np.zeros(block.shape, "f4")
        z[valid] = (x - med) / (1.4826 * mad)
        # Villa checkpoints have a spatial stride. Keep the coordinate origin fixed.
        h, w = valid.shape
        z = np.pad(z, ((0, -h % 32), (0, -w % 32), (0, 0)))
        a = torch.from_numpy(np.ascontiguousarray(z.transpose(2, 0, 1)))[None, None]
        with torch.inference_mode():
            prob = model(a)[0, 0].float().sigmoid().numpy()
        if prob.shape != z.shape[:2] or not np.isfinite(prob).all():
            raise ValueError("Unexpected reader output")
        out[valid] = prob[:h, :w][valid]
        return out

    return apply


def lattice(mesh):
    """Interpolate complete TIFXYZ triangles. No interpolation across masked cells."""
    if mesh.ndim != 3 or mesh.shape[-1] != 3 or min(mesh.shape[:2]) < 2:
        raise ValueError("Expected a ZYX vector at each grid vertex")
    size = 2 * np.asarray(mesh.shape[:2]) - 1
    r, c = np.indices(size, dtype="i4")
    i = np.minimum(r // 2, mesh.shape[0] - 2)
    j = np.minimum(c // 2, mesh.shape[1] - 2)
    a, b = mesh[i, j], mesh[i + 1, j]
    d, e = mesh[i + 1, j + 1], mesh[i, j + 1]
    u = (r - 2 * i)[..., None].astype("f4") * 0.5
    v = (c - 2 * j)[..., None].astype("f4") * 0.5
    p = ((1 - np.maximum(u, v)) * a + np.maximum(u - v, 0) * b
         + np.minimum(u, v) * d + np.maximum(v - u, 0) * e)
    return p


def slab(raw, mesh):
    """Use symmetric ±8.5 voxel support for both depth directions."""
    if raw.shape != (256, 256, 256) or raw.dtype != np.uint8:
        raise ValueError("Expected one 256³ uint8 crop in ZYX")
    points = lattice(mesh)
    w = np.isfinite(points).all(-1)
    dr, dc = np.gradient(points, axis=(0, 1))
    normal = np.cross(dr, dc)
    length = np.linalg.norm(normal, axis=-1)
    valid = w & (length > 1e-5) & np.isfinite(length)
    normal = normal / np.maximum(length[..., None], 1e-6)
    margin = 8.5 * np.abs(normal)
    valid &= ((points >= margin) & (points <= 255 - margin)).all(-1)
    block = np.zeros((*valid.shape, 18), "u1")
    p, n = points[valid], normal[valid]
    values = np.empty((len(p), 18), "u1")
    for j in range(18):
        values[:, j] = ndi.map_coordinates(raw, (p + (8.5 - j) * n).T, order=1)
    block[valid] = values
    return block, valid


def reread(raw, mesh, model):
    """Use the same physical center for the two predictions and restore column order."""
    block, ok = slab(raw, mesh)
    f = model(block[..., 1:], ok)
    r = model(block[:, ::-1, 16::-1], ok[:, ::-1])[:, ::-1]
    return (f + r) * 0.5, ok


def assess(field, mesh, model):
    """Measure model agreement over a fixed central weighting. Missing area adds zero."""
    prob, ok = reread(field.leaves.cube, mesh, model)
    p = lattice(mesh)[ok]
    q = field.at(p) if len(p) else np.empty(0)
    w = np.exp(-0.5 * ((p - 127.5) ** 2).sum(axis=1) / 76.0 ** 2)
    a = prob[ok]
    info = dict(
        pixels=int(ok.sum()),
        reader_support=float(w @ (a * a)),
        agreement=float(w @ (a * q)),
    )
    return prob, ok, info


def local_grid(mesh, base):
    """Match the actual precision of exported native coordinates before reading."""
    base = np.asarray(base, dtype=float)
    return (mesh + base).astype("f4") - base.astype("f4")


def review(field, candidates, model, base=(0, 0, 0)):
    """Score only the proposed sheets. Return the original identities with their maps."""
    rows = []
    for rank, seed, mesh in candidates:
        mesh = local_grid(mesh, base)
        prob, ok, info = assess(field, mesh, model)
        rows.append((rank, seed, mesh, prob, ok, info))
    return rows


def order(rows, method):
    """Stable order on ties. Vote means preserve the original order."""
    if method == "vote":
        return list(rows)
    if method not in ("agreement", "reader_support"):
        raise ValueError(method)
    return sorted(rows, key=lambda a: -a[5][method])


def export(out, rows, *, ridges=False):
    """Write maps for local use. An unsupported pixel has a separate mask."""
    out.mkdir(exist_ok=False)
    report = []
    for i, (rank, _, _, prob, valid, info) in enumerate(rows, 1):
        stem = f"rank-{i:02d}"
        tifffile.imwrite(out / (stem + ".tif"), prob.astype("<f4"), metadata=None)
        tifffile.imwrite(out / (stem + "-valid.tif"), valid.astype("u1") * 255, metadata=None)
        report.append(dict(rank=i, vote_rank=None if ridges else rank, **info))
    (out / "readings.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
