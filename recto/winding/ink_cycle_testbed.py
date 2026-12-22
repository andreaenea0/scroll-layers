# SPDX-License-Identifier: MIT
"""Fixed one-point transfer at eight other locations on each M7 panel."""
import argparse
import json
from pathlib import Path
import numpy as np
from . import ink_cycle, ink_phase as phase, ink_phase_testbed as bench
from .ink_phase_testbed import ink_reread, trial, tie


def choose(obj, q, central):
    # Draw once without regard to class, accuracy, tilt, curvature or local contrast.
    valid = np.flatnonzero(obj.support(q, rim=32) >= 0)
    rng = np.random.default_rng(20261222)
    chosen = [central[0]]
    ids = []
    for i in rng.permutation(valid):
        if np.min(np.linalg.norm(q[i] - np.asarray(chosen), axis=1)) >= 96:
            chosen.append(q[i])
            ids.append(int(i))
            if len(ids) == 8:
                break
    if len(ids) != 8:
        raise ValueError("Check the fixed panel support")
    return ids


def test(name, data, site, shift, m7):
    obj, tensor, row, index, owner, q, central, get = data
    marks = q[[site]] + obj.ax[2] * shift
    y = row["label"][row["known"]][index].astype(bool)
    result = dict(panel=name, site=site, shift=shift, cells=len(index), ink=int(y.sum()), arms={})
    try:
        first = bench.starter(obj, tensor, marks)
        raw = phase.band(obj, first, get, m7)
        graph = (first[::2, ::2].astype(float) - obj.center) @ obj.ax[2]
        seed = tie.chart(obj, marks)[1] / 2
        bank, winner, meta = ink_cycle.candidates(raw, graph, seed)
        result["stability"] = meta["stability"]
    except ValueError as exc:
        # Count a reconstruction failure against both methods. A data error is fatal.
        if "M7" in str(exc) or "registered" in str(exc):
            raise
        result.update(failure=str(exc))
        first = None
        winner = 2
    for name2, j in (("original", 2), ("guarded", winner)):
        if name2 == "guarded" and winner == 2:
            result["arms"][name2] = result["arms"]["original"].copy()
            continue
        error = {}
        try:
            if first is None:
                raise ValueError(result["failure"])
            mesh = phase.fix_sheet(obj, first, marks, bank[j])
        except ValueError as exc:
            d = np.full(len(q), np.inf)
            error = dict(failure=str(exc))
        else:
            p = ink_reread.lattice(mesh)
            dr, dc = np.gradient(p, axis=(0, 1))
            ok = (obj.support(p, rim=10) >= 0) & (np.linalg.norm(np.cross(dr, dc), axis=-1) > 1.0e-6)
            d, _ = trial.base.measure(obj, mesh, np.zeros_like(ok, "f"), ok, q)
        info = trial.geometry(row["xyz"], row["known"], index, d <= 4, owner, trial.PITCH[name])
        result["arms"][name2] = dict(
            reached=int((d <= 4).sum()),
            beyond8=int((d > 8).sum()),
            positive=int(((d <= 4) & y).sum()),
            largest_mm2=info["largest_mm2"],
            **error,
        )
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    source = p.add_mutually_exclusive_group(required=True)
    source.add_argument("--fetch", type=Path)
    source.add_argument("--offline", type=Path)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--panel", choices=list(bench.ACQUISITIONS), required=True)
    a = p.parse_args()
    cache = a.fetch or a.offline
    name = a.panel
    data = bench.setup(name, cache, bool(a.fetch))
    m7 = bench.m7_reader(name, cache, bool(a.fetch))
    indices = choose(data[0], data[5], data[6])
    a.out.mkdir(exist_ok=True, parents=True)
    for k, i in enumerate(indices):
        for shift in (0, -2, 2, -4, 4):
            path = a.out / f"{name}-{k}-{shift}.json"
            if path.exists():
                raise FileExistsError(path)
            row = test(name, data, i, shift, m7)
            with path.open("x") as f:
                json.dump(row, f, indent=2, allow_nan=False)
            print(k, shift, [v["reached"] for v in row["arms"].values()], flush=True)


if __name__ == "__main__":
    main()
