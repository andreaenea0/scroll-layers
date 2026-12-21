"""Compare two-mark methods on cached PHerc. 332 CT strips. Write only counts."""

import argparse
from pathlib import Path
import json
import numpy as np
from scipy import ndimage as ndi

from .ribbon import track_ct

DEVELOPMENT = list(range(16, 21))
CONFIRMATION = [i for i in range(1, 51) if i not in DEVELOPMENT]


def frame(x):
    z, t, r = np.gradient(ndi.gaussian_filter(x, 0.68))
    normalizer = 1 / (z * z + t * t + r * r + 30.0)

    def avg(a):
        return ndi.gaussian_filter(a, (2.0, 2.8, 2.7))[4]

    rr = avg(normalizer * r * r) + 0.003
    ss = avg(normalizer * t * t)
    vv = avg(normalizer * z * z)
    rs = avg(normalizer * r * t)
    rv = avg(normalizer * r * z)
    vs = avg(normalizer * t * z)
    u = 0
    v = 0
    for i in range(6):
        w = np.maximum(0.02, rr + rs * u + rv * v)
        u, v = ((rs + ss * u + vs * v) / w).clip(-1.5, 1.5), ((rv + vs * u + vv * v) / w).clip(
            -1.5, 1.5
        )
    alpha = 1 / np.sqrt(1 + u * u + v * v)
    return -u, -v, alpha


def transport(v, seeds):
    path = np.empty((len(v), len(seeds)))
    path[0] = seeds
    depth = np.arange(v.shape[1])
    for j, row in enumerate(v[1:], 1):
        a = path[j - 1]
        x = np.interp(a, depth, v[j - 1])
        y = np.interp(a + x, depth, row)
        path[j] = a + (x + y) * 0.5
    return path


def farneback(strip, start):
    """Estimate flow independently for each adjacent pair of depth-by-Z images."""
    import cv2

    path = np.empty((strip.shape[1], 2), float)
    path[0] = start
    # Mirror the same nine planes to limit the border effect of the 15-pixel kernel.
    extra = 10
    sections = np.ascontiguousarray(
        np.pad(strip.transpose(1, 0, 2), ((0, 0), (extra, extra), (0, 0)), "reflect")
    )
    z = sections.shape[1] // 2
    radius = np.arange(sections.shape[-1])
    for j in range(1, len(path)):
        field = cv2.calcOpticalFlowFarneback(
            sections[j - 1], sections[j], None, 0.5, 3, 15, 3, 5, 1.2, 0
        )
        path[j] = np.clip(
            path[j - 1] + np.interp(path[j - 1], radius, field[z, :, 0]), 0, len(radius) - 1
        )
    return path


def predict(strip, start):
    full, diagnostic = track_ct(strip, start, details=True)
    return dict(
        static=np.broadcast_to(start, (strip.shape[1], 2)),
        flow=farneback(strip, start),
        tensor=transport(frame(strip)[0], start),
        guide=diagnostic["guide"],
        split=track_ct(strip, start, paired=False),
        no_center=track_ct(strip, start, center=None),
        pair=full,
    )


def count(prediction, truth):
    if prediction.shape != truth.shape or not np.isfinite(prediction).all():
        raise ValueError("Check path")
    err = np.abs(prediction - truth)
    exit_error = np.median(err[-8:], axis=0)
    switched = np.abs(prediction - truth[:, ::-1]) + 2 < err
    contact = truth[1:, 1] - truth[1:, 0] < 8
    return dict(
        directions=1,
        both=int(np.all(exit_error <= 2)),
        single=int(np.sum(exit_error <= 2)),
        far_exit=int(np.sum(exit_error > 6)),
        switched_exit=int(np.sum(switched[-8:].sum(0) > 4)),
        points=int(err[1:].size),
        near=int(np.sum(err[1:] <= 2)),
        far=int(np.sum(err[1:] > 6)),
        switched=int(switched[1:].sum()),
        contact_points=int(2 * contact.sum()),
        contact_near=int((err[1:][contact] <= 2).sum()),
        contact_far=int((err[1:][contact] > 6).sum()),
        midpoint_near=int(np.sum(err[len(err) // 2] <= 2)),
        absolute_error=float(np.sum(err[1:])),
    )


def combine(rows):
    return {k: sum(r[k] for r in rows) for k in rows[0]}


def run(root, indices):
    import cv2

    cv2.setNumThreads(1)
    for i in indices:
        with np.load(Path(root) / f"cuts{i:02d}.npz") as f:
            idx, stacks, starts, refs = (f[k] for k in ("index", "strips", "start", "truth"))
        for j, (key, stack, start, truth) in enumerate(zip(idx, stacks, starts, refs, strict=True)):
            if tuple(key) != (i, j // 2, j % 2) or not np.array_equal(start, truth[0]):
                raise ValueError("Unexpected strip order")
            results = predict(stack, start)
            row = {k: count(v, truth) for k, v in results.items()}
            yield (i, j // 2, j % 2), bool(np.ptp(truth[len(truth) // 2]) < 6), row


def summary(records):
    """Pool within a section or over the whole selected split."""
    result = {}
    for name in records[0][2]:
        rows = [r[name] for _, _, r in records]
        won = np.array([r["both"] for r in rows], bool)
        joint = np.array([r["pair"]["both"] for _, _, r in records], bool)
        t = combine(rows)
        t.update(
            either=int(won.reshape(-1, 2).any(1).sum()),
            bidirectional=int(won.reshape(-1, 2).all(1).sum()),
            gains_to_pair=int(np.sum(joint & ~won)),
            losses_to_pair=int(np.sum(won & ~joint)),
        )
        result[name] = t
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("--development", action="store_true")
    parser.add_argument("--section", type=int, choices=range(1, 51))
    args = parser.parse_args()
    sections = DEVELOPMENT if args.development else CONFIRMATION
    if args.section is not None:
        sections = [args.section]
    all_rows = []
    for i in sections:
        block = list(run(args.cache, [i]))
        print(json.dumps(dict(section=i, counts=summary(block))), flush=True)
        all_rows.extend(block)
    for group, rows in [
        ("all", all_rows),
        ("tight", [r for r in all_rows if r[1]]),
        ("remaining", [r for r in all_rows if not r[1]]),
    ]:
        if rows:
            print(json.dumps(dict(section=group, counts=summary(rows))), flush=True)


if __name__ == "__main__":
    main()
