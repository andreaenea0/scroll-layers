"""An optional adapter for a separate, pinned Scroll Trace Spatial v5 checkout.

This module supplies a moving coordinate frame and a local decision rule. The
upstream checkout provides all neural inference, input features and formats.
"""

import argparse
from dataclasses import replace
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from .relay import contact_price, continue_rows, soft_peak


def inputs(ct, rail, width):
    from surface_grow import grow
    from surface_spatial import trace_inputs

    profile, base, _, normal = grow(ct, rail, width, 2, comparisons=True)
    slab, traces = trace_inputs(ct, profile, base, normal, width, 2)
    return base, normal, slab, traces


def existing(slab, tracks):
    """Call the upstream v5 decoder unmodified, on its own logits."""
    import surface_spatial as src

    cfg = src.configuration()
    p = src.potential(src.fitted(), slab, tracks, cfg.ensemble)
    height = src.decode(p, *src.context_arrays(slab, tracks), cfg)
    return height, p


def bidirectional(slab, tracks, p=None):
    """Read both orders along the expansion axis. Average in the original frame."""
    import surface_spatial as src

    cfg = src.configuration()
    model = src.fitted()
    if p is None:
        p = src.potential(model, slab, tracks, cfg.ensemble)
    second = src.potential(model, slab[::-1], tracks[::-1], cfg.ensemble)
    mean = (p + second[::-1]) * 0.5
    prior, seed, valid = src.context_arrays(slab, tracks)

    def decode(cost):
        score = src.score_field(mean, prior, replace(cfg, contact=cost))
        return soft_peak(score, valid, seed)

    proposal = decode(3.0)
    penalty = contact_price(mean[..., 1], mean[..., 2], proposal)
    y = decode(penalty[..., None])
    # Suppress isolated departures steeper than three depth samples per cell.
    # Preserve the input seam and count any loss of CT support in the benchmark.
    for _ in range(2):
        local = ndi.median_filter(y, 3, mode="nearest")
        y = np.where(np.abs(y - local) > 3, local, y)
        y[len(y) // 2] = seed
    return y


def next_window(slab, seed, init, *, two_pass=False):
    from surface_center import advect, center_offsets

    optical = np.clip(advect(slab, 24, 2) + seed, -24, 24)
    win = center_offsets(slab, init, 24)
    traces = np.stack([init, optical, win], axis=-1).astype("f2")
    bounded = slab.astype("f2")
    if two_pass:
        return bidirectional(bounded, traces)
    return existing(bounded, traces)[0]


def extend(ct, base, normal, initial, *, two_pass=False):
    from functools import partial

    from surface_grow import sample

    reach = len(base) - 1
    offsets = np.arange(-reach - 34, reach + 35)
    slab = sample(ct, base[..., None, :] + offsets[:, None] * normal)
    prediction = continue_rows(slab, initial, partial(next_window, two_pass=two_pass))
    return prediction


def trace(ct, rail, width=64, *, two_pass=False):
    from surface_context import mesh_from_offsets
    from surface_grow import seed_grid

    if width < 24 or width % 2 or width > 128:
        raise ValueError("Use an even half-width between 24 and 128")
    if ct.ndim != 3 or ct.dtype != np.uint8:
        raise ValueError("Expected uint8 ZYX")
    b, n, slab, traces = inputs(ct, rail, 24)
    if two_pass:
        h = bidirectional(slab, traces)
    else:
        h = existing(slab, traces)[0]
    if width > 24:
        b, n = seed_grid(ct, rail, width, 2)
        h = extend(ct, b, n, h, two_pass=two_pass)
    return mesh_from_offsets(ct, b, n, h)


def main():
    from surface_grow import load_crop, read_guide, write_tifxyz

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ct", help="Local uint8 ZYX .npy or Zarr")
    parser.add_argument("guide", type=Path, help="Ordered VC3D or compact control_points JSON in XYZ")
    parser.add_argument("output", type=Path, help="New TIFXYZ directory")
    parser.add_argument("--origin", type=int, nargs=3, default=(0, 0, 0), metavar=("X", "Y", "Z"))
    parser.add_argument("--collection", type=int)
    parser.add_argument("--half-width", type=int, default=64)
    parser.add_argument(
        "--two-pass",
        action="store_true",
        help="Read in both directions and adjust the cost of a possible sheet change",
    )
    a = parser.parse_args()
    if a.output.exists():
        parser.error("Choose a new directory")
    if a.half_width % 2 or not 24 <= a.half_width <= 128:
        parser.error("Use 24..128 in steps of two")
    rail = read_guide(a.guide, a.collection)
    ct, origin = load_crop(a.ct, rail, np.asarray(a.origin), a.half_width + 16)
    mesh = trace(ct, rail - origin, a.half_width, two_pass=a.two_pass)
    write_tifxyz(a.output, mesh, 2, origin)
    print(
        "Finite vertices:",
        np.isfinite(mesh).all(axis=-1).sum(),
        "of",
        mesh.shape[0] * mesh.shape[1],
    )


if __name__ == "__main__":
    main()
