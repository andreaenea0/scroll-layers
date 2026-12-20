"""Audit previously saved proposals against a separately acquired CT label volume."""

import argparse
import ctypes
import json
from pathlib import Path
import numpy as np
from numcodecs import blosc

from .data import PLAN, measure, source_mesh, read_xyz
from .solver import inside, bracket
from .evaluate import baselines, distances
from .restore import inputs, dataset


def crossings(p, d, t, q):
    p, d, t, q = [np.ascontiguousarray(v, np.float64) for v in (p, d, t, q)]
    if (
        p.shape != d.shape
        or p.shape != (len(t), 3)
        or t.ndim != 1
        or q.ndim != 3
        or q.shape[2] != 3
        or any(not np.isfinite(a).all() for a in (p, d, t, q))
    ):
        raise ValueError("Invalid ray or surface")
    out = np.empty_like(t)
    fn = ctypes.CDLL(str(Path(__file__).with_name("crossing.so").resolve())).crossings
    count, ptr = ctypes.c_int, ctypes.c_void_p
    fn.argtypes = [count, ptr, ptr, ptr, ptr, count, count, ptr]
    fn.restype = count
    err = fn(
        len(t),
        p.ctypes.data,
        d.ctypes.data,
        t.ctypes.data,
        q.ctypes.data,
        *q.shape[:2],
        out.ctypes.data,
    )
    if err:
        raise RuntimeError("Triangle intersection failed")
    return out


class Labels:
    def __init__(self, path):
        self.path = Path(path)
        attrs = json.loads((self.path / ".zattrs").read_text())
        info = json.loads((self.path / ".zarray").read_text())
        if (
            attrs["origin_l1"] != [1728, 576, 480]
            or info["shape"] != [1248, 2304, 2208]
            or info["chunks"] != [128] * 3
            or info["dtype"] != "|u1"
            or info["compressor"]["id"] != "blosc"
            or info["dimension_separator"] != "/"
            or attrs["bits"] != {"valid": 1, "material": 2, "centerline": 4, "recto_band": 8}
        ):
            raise ValueError("Expected the PHerc. 139 v1.0 labels")
        self.base = np.array(attrs["origin_l1"], np.int32)
        self.shape = np.array(info["shape"], np.int32)

    def at(self, xyz):
        # L1 voxel j covers L0 centers 2j and 2j+1. Assign by nearest L1 center.
        pos = np.floor((xyz[:, ::-1] + 0.5) / 2.0).astype(np.int32) - self.base
        valid = np.flatnonzero(((pos >= 0) & (pos < self.shape)).all(axis=1))
        value = np.zeros(len(pos), np.uint8)
        if not valid.size:
            return value
        z, y, x = (pos // 128).T
        code = (z * 100 + y) * 100 + x
        order = valid[np.argsort(code[valid], kind="stable")]
        for group in np.split(order, np.flatnonzero(np.diff(code[order])) + 1):
            b = pos[group[0]] // 128
            path = self.path / "/".join(map(str, b))
            if not path.is_file():
                continue
            chunk = np.frombuffer(blosc.decompress(path.read_bytes()), np.uint8).reshape((128,) * 3)
            value[group] = chunk[tuple((pos[group] - 128 * b).T)]
        return value

    def along(self, p, d, t, shift):
        steps = np.arange(81)
        use = steps[None, :] <= t[:, None]
        # Include the exact upper endpoint when testing the valid domain.
        samples = np.minimum(steps[None, :], t[:, None])
        y, x = np.where(steps[None, :] <= np.ceil(t[:, None]))
        xyz = p[y] + d[y] * samples[y, x, None]
        xyz[:, 0] += shift
        data = np.zeros(use.shape, np.uint8)
        data[y, x] = self.at(xyz)
        valid = (((data & 1) != 0) | (steps[None, :] > np.ceil(t[:, None]))).all(axis=1)
        return data, valid


def outcomes(data, t, depths):
    x = np.arange(data.shape[1])[None, :]
    gap = (x > 0) & (x < t[:, None]) & ((data & 1) != 0) & ((data & 2) == 0)
    left = np.maximum.accumulate(gap, axis=1)
    right = np.maximum.accumulate(gap[:, ::-1], axis=1)[:, ::-1]
    center = ((data & 4) != 0) & (x <= t[:, None])
    separated = center & (x >= 6) & (x <= t[:, None] - 6) & left & right & ~gap
    ans = {}
    for key, z in depths.items():
        close = np.abs(z[:, None] - x) <= 4.0
        ans[key] = np.array(
            [np.isfinite(z), (close & center).any(axis=1), (close & separated).any(axis=1)]
        )
    ans["available"] = np.array([np.ones(len(t), bool), center.any(1), separated.any(1)])
    return ans


def tally(hits, mask):
    return dict(n=int(mask.sum()), counts={k: a[:, mask].sum(1).tolist() for k, a in hits.items()})


def audit(labels, f, surfaces, special=None):
    a = f["active"]
    p = f["Q"][a].astype(float)
    d = f["N"][a].astype(float)
    t = f["span"][a].astype(float)
    methods = {k: crossings(p, d, t, q) for k, q in surfaces.items()}
    methods.update(inner=np.zeros(len(t)), outer=t)
    keep = inside(surfaces["review"])[a]
    lab, good = labels.along(p, d, t, 0)
    moved, ok = labels.along(p, d, t, 128)
    actual = outcomes(lab, t, methods)
    null = outcomes(moved, t, methods)
    masks = dict(all=good, retained=good & keep, paired=good & ok, paired_retained=good & ok & keep)
    if special:
        masks.update({k: good & v for k, v in special.items()})
    result = {name: tally(actual, mask) for name, mask in masks.items()}
    result["null"] = tally(null, good & ok)
    result["null_retained"] = tally(null, good & ok & keep)
    return result, dict(active=a, raw=lab, shifted=moved, valid=good, paired=good & ok, **methods)


def prepare(i, volumes, folder, vc):
    if i == 46:
        f, _ = measure(i - 1, i + 1, volumes)
        pred = baselines(f)
        for k in ["review", "supported"]:
            pred[k] = read_xyz(folder / (k + ".tifxyz"))
    else:
        q, _ = source_mesh(i - 1, volumes)
        b, _ = source_mesh(i + 1, volumes)
        f = bracket(q, b)
        f["active"] = f["ok"] & (f["span"] > 4) & (f["span"] < 80)
        pred = {}
        for k in ["review", "supported", "midpoint", "local"]:
            path = folder / (k + ".tifxyz")
            pred[k] = read_xyz(path) if path.is_dir() else np.full_like(q, -1.0)
    for k, j in (("out", i - 1), ("in", i + 1)):
        pred["vc_" + k] = read_xyz(vc / f"{j}-{k}-d")
    r, _ = source_mesh(i, volumes)
    pred["published"] = r
    special = {}
    if i == 46:
        a = f["active"]
        dup = distances(f["Q"][a], r)
        special["lower_near_published"] = dup <= 0.5
        special["lower_far_published"] = dup > 4.0
        covered = inside(pred["supported"])[a]
        special["stricter"] = covered
    return f, pred, special


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cohort", choices=["study", "development", "test"])
    parser.add_argument("labels", type=Path)
    parser.add_argument("proposals", type=Path)
    parser.add_argument("vc", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument(
        "--profiles", action="store_true", help="Save the sampled label rays locally"
    )
    inputs(parser)
    args = parser.parse_args()
    args.out.mkdir(parents=True)
    labels = Labels(args.labels)
    ids = PLAN["evaluation"][args.cohort]
    for i in [ids] if args.cohort == "study" else ids:
        folder = args.proposals if i == 46 else args.proposals / str(i)
        f, surfaces, special = prepare(i, dataset(args), folder, args.vc)
        result, rays = audit(labels, f, surfaces, special)
        if args.profiles:
            np.savez_compressed(args.out / f"{i}.npz", **rays)
        (args.out / f"{i}.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
        print(json.dumps([i, result["all"]]), flush=True)


if __name__ == "__main__":
    main()
