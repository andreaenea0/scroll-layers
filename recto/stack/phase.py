"""Evaluate both single-gap meshes against the released winding model on CPU."""

import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np
import torch

from recto.winding.physical import crossings
from recto.winding.solver import frame, inside, unit

from .blocks import Grid
from .input import Scan, measure
from .material import alternatives, arguments

SOURCE_SHA256 = "5ce838ea064464005985b397a5fd4d97bb0eb4e4753d409ab068355d5d14bf43"
WEIGHT_SHA256 = "805a868c5ef518e4edb567ac2ddc63dfbf870f21b1164ae1642baa1781ad8f02"


def network(model, weights):
    for path, sha in ((model, SOURCE_SHA256), (weights, WEIGHT_SHA256)):
        if hashlib.sha256(path.read_bytes()).hexdigest() != sha:
            raise ValueError(f"Unexpected digest of {path}")
    spec = importlib.util.spec_from_file_location("villa_winding", model)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    ck = torch.load(weights, map_location="cpu", weights_only=True)
    m = mod.WindingModel(ck["config"]["model"])
    m.load_state_dict(ck["model"])
    m.eval()
    return m


def windows(q):
    locs = [(152, 228), (114, 150)]
    # use a regular grid inside the extents of the valid rows and columns
    ok = inside(q)
    y0, x0 = np.min(np.argwhere(ok), 0)
    y1, x1 = np.max(np.argwhere(ok), 0)
    points = np.argwhere(ok)
    for y in y0 + (y1 - y0) * (np.arange(5) + 0.5) / 5:
        for x in x0 + (x1 - x0) * (np.arange(8) + 0.5) / 8:
            locs.append(tuple(map(int, points[np.argmin(np.sum((points - [y, x]) ** 2, axis=1))])))
    return locs


def slab(origin, d, m, vol):
    a = unit(np.cross(np.eye(3)[np.argmin(np.abs(d))], d))
    b = np.cross(d, a)
    axes = (9.6 / 8.64) * np.array([a, b, d])
    shape = (128, 128, 384)
    half = (np.array(shape) - 1) / 2.0
    start = origin - half @ axes
    vox = vol.affine(start[::-1], axes[:, ::-1].T, shape, fill=0).clip(0, 255).astype(np.uint8)
    with torch.inference_mode():
        im = torch.from_numpy(vox[None])
        ans = m(im, torch.ones_like(im, dtype=torch.bool))
        phi = ans["phase"][0].cpu().numpy()

    if phi.shape != shape or not np.isfinite(phi).all():
        raise ValueError("Invalid phase")
    return phi, vox, axes


def assess(phi, vox, origin, axes, rc, meshes):
    # Column centers in 96 x 96 central window.
    y, x = np.indices((96, 96)).reshape(2, -1) + 16
    spacing = np.linalg.norm(axes[2])
    X = origin + np.stack([y - 63.5, x - 63.5], axis=1) @ axes[:2]
    D = np.broadcast_to(axes[2] / spacing, X.shape)
    limit = 100.0
    zz = {
        k: crossings(X - D * limit, D, np.full(len(X), 2 * limit), q) - limit
        for k, q in meshes.items()
    }
    active = (vox[y, x, 100:284] == 0).sum(axis=1) == 0

    def interp(h):
        c = 191.5 + np.where(np.isfinite(h), h, 0) / spacing
        a = np.floor(c).astype(int)
        b = c - a
        return np.where(np.isfinite(h), phi[y, x, a] * (1 - b) + phi[y, x, a + 1] * b, np.nan)

    phase = {name: interp(z) for name, z in zz.items()}
    results = {}
    for lo in [58, 60]:
        k = str(lo + 1)
        l, u = str(lo), str(lo + 2)
        valid = (
            active
            & np.isfinite(zz[l])
            & np.isfinite(zz[u])
            & (zz[l] + 4 < zz[u])
            & (zz[l] + 80 > zz[u])
        )
        dt = phase[u] - phase[l]
        stats = dict(total=len(X), valid=int(valid.sum()), center=list(rc))
        stats["gap"] = (
            np.percentile(dt[valid], [10, 50, 90]).round(4).tolist() if valid.any() else []
        )
        stats["buckets"] = [
            int(v) for v in np.histogram(dt[valid], [-np.inf, 0.5, 1.5, 2.5, np.inf])[0]
        ]
        for name, val in phase.items():
            if not name.endswith(k):
                continue
            has = valid & np.isfinite(zz[name]) & (zz[name] > zz[l]) & (zz[name] < zz[u])
            s, t = val - phase[l], phase[u] - val
            match = has & (s >= 0.5) & (s < 1.5) & (t >= 0.5) & (t < 1.5)
            good = valid & (dt >= 1.5) & (dt < 2.5)
            hit = good & match
            one = valid & (dt >= 0.5) & (dt < 1.5)
            sq = (np.abs(s - 1) + np.abs(t - 1)) * 0.5
            stats[name[:-2]] = [
                int(has.sum()),
                int(match.sum()),
                int(hit.sum()),
                int((has & one).sum()),
                round(float(sq[has].sum()), 3),
            ]
        results[k] = stats
    return results


def main():
    parser = arguments()
    parser.add_argument("--source", type=Path, required=True, help="Pinned winding_model.py")
    parser.add_argument("--checkpoint", type=Path, required=True, help="Pinned ckpt_final.pth")
    args = parser.parse_args()
    args.out.mkdir(parents=True)
    torch.set_num_threads(2)
    m = network(args.source, args.checkpoint)
    data = Scan(1447, args.fetch, online=True, m7=args.m7)
    vol = Grid(data.keys["raw"] + "/0", args.fetch)
    meshes = {str(i): data.grid(i)[0] for i in [58, 60, 62]}
    for lo, folder in [(58, args.inner), (60, args.outer)]:
        f, _, _ = measure(data, lo, lo + 2, 1)
        for k, b in alternatives(f, folder, args.vc, lo).items():
            meshes[k + str(lo + 1)] = b
    q = meshes["60"]
    normals = frame(q)
    for i, rc in enumerate(windows(q)):
        phi, vox, axes = slab(q[rc], normals[rc], m, vol)
        result = assess(phi, vox, q[rc], axes, rc, meshes)
        (args.out / f"site-{i}.json").write_text(
            json.dumps(result, indent=2, allow_nan=False) + "\n"
        )
        print(json.dumps([i, result]), flush=True)


if __name__ == "__main__":
    main()
