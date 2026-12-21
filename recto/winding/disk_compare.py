"""Evaluate the two one-point tracers on the original Seed Surface cases."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from .disk import predict, tangent
from .front import build


def positions(ref, seed, axes):
    p = ref.reshape(-1, 3)
    x = (p - seed) @ axes.T
    valid = (
        (np.linalg.norm(x[:, :2], axis=1) <= 116)
        & (np.linalg.norm(p - seed, axis=1) > 1)
        & (p[:, 0] >= 0)
    )
    return x[valid]


def errors(xyz, z, ok, pitch):
    x, y, v = xyz.T
    ij = [(y + 120) / pitch, (x + 120) / pitch]
    complete = ndi.map_coordinates(ok.astype(float), ij, order=1) >= 1 - 1.0e-9
    dif = np.abs(ndi.map_coordinates(z, ij, order=1) - v)
    return dif, complete


def stats(error, valid, shared):
    return dict(
        support=int(valid.sum()),
        within=[int((valid & (error <= k)).sum()) for k in (1, 2, 4)],
        bad=int((valid & (error > 6)).sum()),
        sum_error=float(error[valid].sum()),
        sum_error_shared=float(error[shared].sum()),
        within_shared=int((shared & (error <= 2)).sum()),
        sum_error_dense=float(error.sum()),
        within_dense=int((error <= 2).sum()),
        bad_dense=int((error > 6).sum()),
    )


def compare(peer, case):
    gt, seed, _ = peer.reference(case, False)
    block, origin = peer.box(case["surface"], seed - 150, seed + 150)
    axes, _, maps, ok = peer.trace(block, seed - origin)
    local = tangent(block, seed - origin)
    if not np.allclose(local, axes, atol=2.0e-6, rtol=0.0):
        raise ValueError("Check seed tangent frame")
    _, z, mask, _, _ = predict(block, seed - origin, axes)
    i, j = case["ij"]
    points = positions(gt[i - 9 : i + 10, j - 9 : j + 10], seed, axes)
    a, ka = errors(points, maps["fused"], ok, 4)
    b, kb = errors(points, z, mask, 2)
    c, kc = errors(points, z[::2, ::2], mask[::2, ::2], 4)
    if not all(np.isfinite(v).all() for v in (a, b, c)):
        raise ValueError("Nonfinite error")
    both = ka & kb
    return dict(
        id=case["id"],
        scroll=case["ph"],
        m7_sha256=hashlib.sha256(block).hexdigest(),
        n=len(points),
        shared=int(both.sum()),
        seed_surface=stats(a, ka, both),
        disk=stats(b, kb, both),
        disk_pitch4=stats(c, kc, ka & kc),
        shared_pitch4=int((ka & kc).sum()),
    )


def summary(records):
    out = {}
    for method in ["seed_surface", "disk", "disk_pitch4"]:
        n = sum(r["n"] for r in records)
        rows = [r[method] for r in records]
        k = sum(r["support"] for r in rows)
        shared = sum(r["shared" if method != "disk_pitch4" else "shared_pitch4"] for r in records)
        out[method] = dict(
            samples=n,
            complete=k,
            within=np.asarray([r["within"] for r in rows]).sum(0).tolist(),
            mean_recall=float(np.mean([r[method]["within"][1] / r["n"] for r in records])),
            bad=sum(r["bad"] for r in rows),
            dense_mae=sum(r["sum_error_dense"] for r in rows) / n,
            dense_bad=sum(r["bad_dense"] for r in rows),
            dense_within=sum(r["within_dense"] for r in rows),
            common_mae=sum(r["sum_error_shared"] for r in rows) / shared if shared else None,
            common=shared,
            accepted_mae=sum(r["sum_error"] for r in rows) / k if k else None,
        )
    pairs = [r["disk"]["within"][1] - r["seed_surface"]["within"][1] for r in records]
    return dict(
        metrics=out,
        wins=sum(v > 0 for v in pairs),
        ties=pairs.count(0),
        losses=sum(v < 0 for v in pairs),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("group", choices=["cases", "holdout", "external"])
    parser.add_argument("out", type=Path)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--build", action="store_true")
    args = parser.parse_args()
    import ridge

    root = Path(ridge.__file__).parent
    if args.out.exists():
        parser.error("Use a new output file")
    ridge.CACHE = args.cache
    if args.build:
        build()
    records = []
    for case in json.loads((root / (args.group + ".json")).read_text()):
        record = compare(ridge, case)
        records.append(record)
        print(record["id"], record["n"], flush=True)
    result = dict(group=args.group, summary=summary(records), records=records)
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(json.dumps([args.group, result["summary"]]))


if __name__ == "__main__":
    main()
