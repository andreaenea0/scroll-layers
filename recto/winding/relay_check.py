"""Show one suspect location and downstream risk when extending a four-mark trace.

No labels, second model or additional model calls. All coordinates in an exported
point collection are measured in the CT voxel frame after adding crop origin.
"""

import argparse
import json
from pathlib import Path
import uuid
import numpy as np
from scipy import ndimage as ndi

from . import relay_spatial as rs
from .relay import continue_rows


def evidence(y, probs):
    """Look for another surface or a competing target peak on the same ray."""
    d = (probs.shape[-2] - 1) // 2
    distance = np.abs(np.arange(-d, d + 1) - y[..., None])
    target, other = probs[..., 2], probs[..., 1]
    near = np.where(distance <= 2, other, 0).max(-1)
    band = np.where(distance <= 6, other, 0).max(-1)
    alternate = np.where(distance >= 5, target, 0).max(-1)
    chosen = np.take_along_axis(other, distance.argmin(-1)[..., None], axis=-1)[..., 0]
    top = np.where(distance <= 2, target, 0).max(-1)
    return np.stack([near, band, alternate, chosen, top], -1)


def capture(raw, base, normal, initial, probs):
    """Reuse the overlapping reverse half that the forward pass discards."""
    from surface_grow import sample
    from surface_center import advect, center_offsets

    reach = len(base) - 1
    offsets = np.arange(-reach - 34, reach + 35)
    image = sample(raw, base[..., None, :] + offsets[:, None] * normal)
    votes = [(len(base) // 2, 0, initial, evidence(initial, probs))]
    last = []

    def predict(slab, seed, p):
        optical = np.clip(advect(slab, 24, 2) + seed, -24, 24)
        win = center_offsets(slab, p, 24)
        tr = np.stack([p, optical, win], axis=-1).astype("f2")
        y, cls = rs.existing(slab.astype("f2"), tr)
        last.append(evidence(y, cls))
        return y

    def observe(k, d, nxt):
        votes.append((k, d, nxt, last.pop()))

    h = continue_rows(image, initial, predict, observe=observe)
    s = np.full(h.shape + (5,), np.nan, dtype="f")
    err = np.zeros(h.shape, dtype="f")
    for k, d, nxt, values in votes:
        r = slice(k - 12, k + 13)
        delta = np.abs(h[r] - nxt)
        np.maximum(err[r], delta, out=err[r])
        if d:
            a = np.arange(1, 13)
            s[k + d * a] = values[12 + d * a]
        else:
            s[r] = values
    if not np.isfinite(s).all() or not np.isfinite(h).all():
        raise ValueError("Incomplete continuation. Use a larger crop or a shorter reach.")
    return h, s, err


def steps(h):
    """Largest incident offset discontinuity at each vertex."""
    d = np.zeros_like(h)
    for ax in range(2):
        df = np.abs(np.diff(h, axis=ax))
        for sh in [0, 1]:
            pads = [(0, 0)] * 2
            pads[ax] = (sh, 1 - sh)
            np.maximum(d, np.pad(df, pads), out=d)
    return d


def propagate(r):
    """Carry unresolved ambiguity away from the guide, diffusing it laterally."""
    score = r.copy()
    mid = len(r) // 2
    for sign in [-1, 1]:
        for it in range(1, mid + 1):
            k = mid + sign * it
            score[k] = np.maximum(r[k], ndi.gaussian_filter1d(score[k - sign], 0.45))
    return score


def maps(h, s, err):
    """Combine disagreements over the same ray with the network's competing peaks."""
    near, band, alt, foreign, top = s.transpose(2, 0, 1)

    def blur(a, sigma=1.8):
        return ndi.gaussian_filter(a, sigma, mode="nearest")

    hit = blur((0.01 + foreign + 0.6 * near) * (0.6 + band) * (0.2 + alt), 1.25)
    overlap = (0.15 + blur(err)) * hit
    mid = len(h) // 2
    distance = np.abs(np.arange(len(h))[:, None] - mid) / mid
    jump = steps(h)
    downstream = (
        propagate(overlap) * distance * np.sqrt(0.015 + blur(foreign, 1.0)) * np.sqrt(0.015 + top)
    )
    rank = float(np.sqrt(np.mean(downstream**2)))
    location = downstream * (0.5 + np.sqrt(jump))
    return rank, location, downstream, jump, foreign


def peak(field, valid):
    if not valid.any():
        raise ValueError("No supported vertices")
    return tuple(map(int, np.unravel_index(np.where(valid, field, -np.inf).argmax(), field.shape)))


def export(destination, mesh, origin, rank, location, downstream):
    """Keep the original output coordinates. Add one point and a numerical review map."""
    from PIL import Image

    supported = np.isfinite(mesh).all(axis=2)
    i, j = peak(location, supported)
    xyz = (mesh[i, j] + np.asarray(origin)).astype(float).tolist()
    point = dict(p=xyz, creation_time=0, wind_a=None)
    marks = dict(
        uuid=str(uuid.uuid4()),
        name=f"Relay check {destination.name}",
        color=[1.0, 0.46, 0.08],
        points={"1": point},
        metadata=dict(winding_is_absolute=False),
    )
    collection = dict(vc_pointcollections_json_version="1", collections={"1": marks})
    (destination / "review.json").write_text(
        json.dumps(collection, indent=2, allow_nan=False) + "\n"
    )
    report = dict(
        review_score=rank, row=i, column=j, xyz=xyz, units="ranking score, not a probability"
    )
    (destination / "priority.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    Image.fromarray(np.where(supported, downstream, -1).astype("f")).save(destination / "risk.tif")
    return report


def main():
    from surface_grow import seed_grid, load_crop, read_guide, write_tifxyz
    from surface_context import mesh_from_offsets

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ct", help="Local uint8 ZYX .npy or Zarr")
    parser.add_argument("guide", type=Path, help="VC3D or compact control_points JSON in XYZ")
    parser.add_argument("output", type=Path, help="New TIFXYZ directory")
    parser.add_argument("--origin", type=int, nargs=3, default=(0, 0, 0))
    parser.add_argument("--collection", type=int)
    args = parser.parse_args()
    if args.output.exists():
        parser.error("Choose a new directory")
    rail = read_guide(args.guide, args.collection)
    ct, origin = load_crop(args.ct, rail, np.asarray(args.origin), 80)
    rail = rail - origin
    _, _, slab, tracks = rs.inputs(ct, rail, 24)
    h0, probs = rs.existing(slab, tracks)
    b, n = seed_grid(ct, rail, 64, 2)
    h, s, err = capture(ct, b, n, h0, probs)
    mesh = mesh_from_offsets(ct, b, n, h)
    rank, location, risk, _, _ = maps(h, s, err)
    write_tifxyz(args.output, mesh, 2, origin)
    print(json.dumps(export(args.output, mesh, origin, rank, location, risk)))


if __name__ == "__main__":
    main()
