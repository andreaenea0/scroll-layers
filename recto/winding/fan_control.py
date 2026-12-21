"""Replay the comparison crop with the pinned HoloLock 0.5.1 CPU implementation."""

import argparse
import hashlib
from pathlib import Path

import hololock.pipeline as pipeline
import hololock.stage1_crest as C
import hololock.unwrap as H
import numpy as np

from recto.stack.blocks import Grid
from recto.stack.input import Scan

from .fan import CT, LOW, M7, SHAPE


class Selected:
    def __init__(self, lut, vals):
        self.lut = lut
        self.vals = vals

    def __getitem__(self, key):
        if not all(np.array_equal(a, b) for a, b in zip(key, self.lut)):
            raise ValueError("Check cell selections")
        return self.vals


def streamed(ct, m7, umb, lo, *, step=72, cell=6, threshold=0.24, **kw):
    assert kw.get("compact", False) and step % cell == 0
    z, h, w = ct.shape
    levels = C._ct_levels
    globals1 = levels(ct)
    C._ct_levels = lambda data: globals1
    prob = np.empty(ct.shape, "f4")
    smooth = np.empty(ct.shape, "f4")
    risk = np.empty(prob[::2, ::2, ::2].shape, "f4")
    key_list = []
    data_list = []
    try:
        for i in range(0, z, step):
            stop = min(i + step, z)
            start = max(i - 24, 0)
            end = min(stop + 24, z)
            res = C.compute_stage1_features(
                ct[start:end], m7[start:end], umb[start:end], lo + np.array([0, 0, start]), **kw
            )
            k = i - start
            prob[i:stop] = res["prob"][k : k + stop - i]
            smooth[i:stop] = res["ct_smooth"][k : k + stop - i]
            risk[i // 2 : (stop + 1) // 2] = res["junction_risk_s2"][
                k // 2 : (stop + 1 - start) // 2
            ]
            gz, gy, gx = (stop - i) // cell, h // cell, w // cell
            if gz:
                cropped = prob[i : i + gz * cell, : gy * cell, : gx * cell]
                flat = (
                    cropped.reshape(gz, cell, gy, cell, gx, cell)
                    .transpose(0, 2, 4, 1, 3, 5)
                    .reshape(gz, gy, gx, cell**3)
                )
                which = np.nonzero(flat.max(axis=-1) >= threshold)
                pick = flat.argmax(axis=-1)[which]
                vz, vy, vx = np.unravel_index(pick, (cell,) * 3)
                iz, iy, ix = [idx * cell + value for idx, value in zip(which, (vz, vy, vx))]
                key_list.append(np.stack([iz + i, iy, ix]))
                data_list.append(
                    np.stack([s[iz + k, iy, ix] for g in ("st_j", "st_f") for s in res[g]])
                )
                del flat
            del res
    finally:
        C._ct_levels = levels
    lut = np.concatenate(key_list, axis=1)
    data = np.concatenate(data_list, axis=1)
    mat = [Selected(lut, v) for v in data]
    return dict(
        prob=prob,
        ct_smooth=smooth,
        junction_risk_s2=risk,
        st_j=mat[:6],
        st_f=mat[6:],
        umb_xy_at_z=umb,
        lo_xyz=lo,
        device="cpu",
    )


def gradient_axis(v):
    g = Grid(v.keys["raw"] + "/4", v.cache)
    first, last = 12752 // 16, 14287 // 16 + 2
    lower = g.cube((first, 0, 0), (last, *g.shape[1:]), fill=0)
    knots = []
    for j, sl in enumerate(lower):
        gy, gx = np.gradient(sl.astype("f4"))
        mag = np.hypot(gx, gy)
        if not (mag > 0).any():
            continue
        valid = mag > np.percentile(mag[mag > 0], 85)
        if valid.sum() < 200:
            continue
        y, x = np.nonzero(valid)
        step = max(1, len(x) // 3500)
        row = np.column_stack([x[::step], y[::step]])
        T = np.column_stack(
            [(-gy[valid] / mag[valid])[::step], (gx[valid] / mag[valid])[::step]]
        ).astype(float)
        center = np.linalg.solve(T.T @ T + 1e-6 * np.eye(2), T.T @ (row * T).sum(axis=1)) * 16
        knots.append([(j + first) * 16, *center])
    K = np.asarray(knots)
    return np.column_stack([np.interp(np.arange(12752, 14288), K[:, 0], K[:, i]) for i in [1, 2]])


def data(path, digest):
    x = np.load(path, mmap_mode="r", allow_pickle=False)
    if x.shape != SHAPE or x.dtype != np.uint8 or hashlib.sha256(x).hexdigest() != digest:
        raise ValueError(f"Check crop {path}")
    return x


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--m7", type=Path, required=True, help="uint8 NPY crop from fan")
    parser.add_argument("--ct", type=Path, required=True, help="Corresponding raw CT crop")
    parser.add_argument("--fetch", type=Path, required=True, help="Public L4 cache")
    parser.add_argument(
        "--direct", action="store_true", help="Use the original in-memory first stage"
    )
    parser.add_argument(
        "--inputs-only",
        action="store_true",
        help="Check both volumes and write the estimated axis only",
    )
    parser.add_argument(
        "--export",
        type=int,
        choices=[80, 1600],
        default=80,
        help="1600 for the additional sensitivity run",
    )
    args = parser.parse_args()
    if args.out.exists():
        parser.error("Use a new folder")
    m = data(args.m7, M7)
    a = data(args.ct, CT)
    axis = gradient_axis(Scan(1447, args.fetch, online=True))
    args.out.mkdir(parents=True)
    np.save(args.out / "axis.npy", axis)
    print("axis", hashlib.sha256(axis).hexdigest(), axis[[0, 768, -1]], flush=True)
    if args.inputs_only:
        return
    base = pipeline.compute_stage1_features
    if not args.direct:
        if base is not C.compute_stage1_features:
            raise ValueError("Check upstream feature function")
        pipeline.compute_stage1_features = streamed
    try:
        H.unwrap_volume(
            scroll="PHerc1447",
            shape_zyx=m.shape,
            umb_xy_at_z=axis,
            lo_xyz=np.array(LOW),
            voxel_um=8.64,
            out_dir=args.out / "whole",
            ct=a,
            m7=m,
            slab_z=448,
            overlap_z=84,
            tile_xy=576,
            overlap_xy=128,
            cell_stride=6,
            mesh_step_vx=3.0,
            min_sheet_surfels=25,
            max_grids=1600,
            max_export=args.export,
            relax_iters=56,
            flatten_method="lscm_slim",
            slim_iters=8,
            use_mps=False,
            verbose=True,
        )
    finally:
        pipeline.compute_stage1_features = base


if __name__ == "__main__":
    main()
