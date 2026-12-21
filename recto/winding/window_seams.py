"""Audit every connecting face in a polar window using both acquisitions at fixed z."""

import argparse
import json
import uuid
from pathlib import Path

import numpy as np

from recto.stack.input import Scan

from .corroborate import signals
from .polar import directions


def cross_sections(path):
    with np.load(path) as a:
        x = a["radius2"].astype(float) * 0.5
        ctr = a["ctr"]
        z0, start = int(a["z0"]), int(a["start"])
    if x.ndim != 2 or x.min() <= 0 or list(ctr) != [3100, 3450] or z0 % 2:
        raise ValueError("Check PHerc. 139 window")
    dirs = directions(4096)
    cols = np.arange(x.shape[1] - 1)
    left = dirs[(cols + start) % 4096]
    right = dirs[(cols + start + 1) % 4096]
    outward = left + right
    outward /= np.linalg.norm(outward, axis=1)[:, None]
    n = np.column_stack([outward, np.zeros(len(cols))])
    entries = []
    for i in np.flatnonzero((z0 + 2 * np.arange(1, len(x))) % 192 == 0):
        # The crossing is between i and i+1. Use i-1 to i and i+1 to i+2 as controls.
        if i < 1 or i + 2 >= len(x):
            raise ValueError("Not enough rows to place both controls")
        points = []
        for j in [i - 1, i, i + 1, i + 2]:
            xy = ctr + 0.5 * (x[j, :-1, None] * left + x[j, 1:, None] * right)
            points.append(np.column_stack([xy, np.full(len(xy), z0 + 2 * j)]))
        entries.append((int(z0 + 2 * (i + 1)), np.stack(points, axis=1)))
    if not entries:
        raise ValueError("No crossing")
    points = np.concatenate([q for z, q in entries], axis=0)
    z = np.repeat([z for z, q in entries], len(cols))
    c = np.tile(cols, len(entries))
    return (
        dict(
            p=points.reshape(-1, 3),
            n=np.repeat(np.tile(n, (len(entries), 1)), 4, axis=0),
            r=z.repeat(4),
            c=c.repeat(4),
        ),
        z,
        c,
    )


def corr(x, y, shift=0):
    a = x[:, 12:37].astype(float)
    b = y[:, 12 + shift : 37 + shift].astype(float)
    a -= a.mean(1)[:, None]
    b -= b.mean(1)[:, None]
    return np.einsum("ij,ij->i", a, b) / np.maximum(
        1.0e-10, np.linalg.norm(a, axis=1) * np.linalg.norm(b, axis=1)
    )


def scores(raw):
    a, b, c, d = raw.reshape(-1, 4, 49).transpose(1, 0, 2)
    return np.column_stack(
        (corr(b, c), 0.5 * (corr(a, b) + corr(c, d)), corr(b, c, -12), corr(b, c, 12))
    )


def summarize(scores):
    near, ctrl, low, high = scores.T
    return dict(
        across=float(near.mean()),
        inside=float(ctrl.mean()),
        minus6=float(low.mean()),
        plus6=float(high.mean()),
        below25=int((near < 0.25).sum()),
        shift_wins=int((np.maximum(low, high) > near).sum()),
    )


def measure(v, path, markers=None):
    a, z, _ = cross_sections(path)
    x, _ = signals(v, a, "raw")
    y, _ = signals(v, a, "jan")
    valid = ((x.min(1) > 0) & (y.min(1) > 0)).reshape(-1, 4).all(1)
    first, second = scores(x), scores(y)
    rows = []
    weak = valid & (first[:, 0] < 0.25) & (second[:, 0] < 0.25)
    if markers is not None:
        centers = a["p"].reshape(-1, 4, 3)[:, 1:3].mean(axis=1)
        for t in np.unique(z):
            loc = weak & (z == t)
            if not loc.any():
                continue
            points = {}
            for q in centers[loc]:
                points[str(1 + sum(len(v["points"]) for v in markers.values()) + len(points))] = (
                    dict(p=q.tolist(), creation_time=0, wind_a=None)
                )
            markers[str(len(markers) + 1)] = dict(
                uuid=str(uuid.uuid4()),
                name=f"{path.stem} near z {t}",
                points=points,
                metadata=dict(winding_is_absolute=False),
                color=[1.0, 0.35, 0.1],
            )
    for t in [*np.unique(z), None]:
        allrows = (z == t) if t is not None else np.ones(len(z), bool)
        mask = valid & allrows
        if not mask.any():
            raise ValueError("No paired profiles")
        rows.append(
            dict(
                z=int(t) if t is not None else None,
                faces=int(allrows.sum()),
                paired=int(mask.sum()),
                raw=summarize(first[mask]),
                jan=summarize(second[mask]),
                weak_both=int(((first[mask, 0] < 0.25) & (second[mask, 0] < 0.25)).sum()),
            )
        )
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("windows", type=Path, nargs="+")
    parser.add_argument("--fetch", type=Path, required=True)
    parser.add_argument(
        "--review",
        type=Path,
        help="New VC3D v1 point collection document for an isolated review copy",
    )
    args = parser.parse_args()
    if args.review and args.review.exists():
        parser.error("Use a new marker file")
    markers = {} if args.review else None
    v = Scan(139, args.fetch, online=True)
    for path in args.windows:
        print(
            json.dumps(dict(window=path.name, rows=measure(v, path, markers)), allow_nan=False),
            flush=True,
        )

    if args.review:
        doc = dict(vc_pointcollections_json_version="1", collections=markers)
        with args.review.open("x", encoding="utf-8") as file:
            file.write(json.dumps(doc, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
