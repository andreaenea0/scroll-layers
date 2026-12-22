# SPDX-License-Identifier: MIT
"""Unwrap M7 layer phase around a coarse native-height graph and five marks.

Input arrays match the quarter-pitch chart. Heights and depths are native
voxels along axes[2]. This is a development solver. Parameters were explored
on PHerc. 846B. It does not open a mesh, text, or reference during inference.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi
from scipy.fft import dctn, idctn


def _profiles(raw, offset, radius):
    """Sample every two voxels around a fractional offset, zero outside the band."""
    out = np.empty((*offset.shape, 2 * radius + 1), dtype="f4")
    for start in range(0, len(raw), 24):
        part = slice(start, start + 24)
        center = np.clip(offset[part] * 0.5, -32, 31.99)
        i = np.floor(center).astype("i2") + 32
        frac = (center - i + 32)[..., None]
        rows = np.pad(raw[part].reshape(-1, 65), ((0, 0), (radius, radius + 1)))
        windows = np.lib.stride_tricks.sliding_window_view(rows, 2 * radius + 1, axis=-1)
        ix = np.arange(i.size)
        a = windows[ix, i.ravel()].reshape(*i.shape, -1)
        b = windows[ix, i.ravel() + 1].reshape(*i.shape, -1)
        out[part] = (1 - frac) * a + frac * b
    return out


def _phase(raw, depth, offset, graph, blur):
    """Demodulate repeating ridges with a local, slope-corrected period."""
    dy, dx = np.gradient(ndi.gaussian_filter(graph + offset, 3.0))
    # A separation of 12 along the normal projects to a larger gap on
    # a chart-depth ray. Both tangent directions have pitch four.
    period = np.clip(12 * np.sqrt(1 + (dy**2 + dx**2) / 16), 9.5, 20)
    bank = np.linspace(9.5, 20, 6, dtype="f4")
    z = depth.astype("f4")
    weight = np.exp(-0.5 * (z[None, :] / (bank * 0.46)[:, None]) ** 2)
    weight /= weight.sum(1, keepdims=True)
    arg = 2 * np.pi * z / bank[:, None]
    kernels = np.concatenate([weight * np.cos(arg), weight * np.sin(arg)]).T.copy()
    field = np.empty((2, *graph.shape), dtype="f4")
    for start in range(0, len(raw), 32):
        part = slice(start, start + 32)
        profiles = _profiles(raw[part], offset[part], 32)
        value = profiles.reshape(-1, 65) @ kernels
        index = (period[part].ravel() - bank[0]) / (bank[1] - bank[0])
        cell = np.clip(index.astype(int), 0, len(bank) - 2)
        frac = index - cell
        rows = np.arange(len(cell))
        for k in (0, 1):
            ids = cell + k * len(bank)
            v = (1 - frac) * value[rows, ids] + frac * value[rows, ids + 1]
            field[k, part] = v.reshape(*period[part].shape)
    a, b = ndi.gaussian_filter(field, (0.0, blur, blur))
    return np.arctan2(b, a) / (2 * np.pi), np.hypot(a, b), period


def _div(y, x):
    """Adjoint of forward differences with free boundaries."""
    out = np.zeros((len(y) + 1, y.shape[1]), "f4")
    out[1:] += y
    out[:-1] -= y
    out[:, 1:] += x
    out[:, :-1] -= x
    return out


def _integrate(gy, gx, wy, wx, tether):
    """Integrate edge shifts with curvature penalty and confidence weights.

    Each cosine-transform solve minimizes a quadratic with uniform edge
    weights. For uncertain edges the next iteration keeps some of its own
    current slope, a majorization step for weighted least squares.
    """
    fy, fx = [(2 * np.sin(np.arange(n) * np.pi / (2 * n))) ** 2 for n in (len(gx), gy.shape[1])]
    lap = (fy[:, None] + fx).astype("f4")
    inv = 1 / (lap + 0.1 * lap * lap + tether)

    def solve(y, x):
        return idctn(dctn(_div(y, x), norm="ortho") * inv, norm="ortho")

    value = solve(gy, gx)
    for _ in range(4):
        y, x = np.diff(value, axis=0), np.diff(value, axis=1)
        value = solve(y + wy * (gy - y), x + wx * (gx - x))
    return value


def _lift(phase, amplitude):
    """Select the integer sheet ordinal in addition to the local wrapped phase."""
    gy, gx = np.diff(phase, axis=0), np.diff(phase, axis=1)
    strength = np.minimum(1, amplitude / 48) ** 3
    wy = np.minimum(strength[:-1], strength[1:])
    wx = np.minimum(strength[:, :-1], strength[:, 1:])
    smooth = _integrate(gy - np.rint(gy), gx - np.rint(gx), wy, wx, 1e-6)
    # Anchor the integration constant by a circular mean of the phase residuals.
    angle = (phase - smooth) * (2 * np.pi)
    gauge = np.arctan2(np.sum(amplitude * np.sin(angle)), np.sum(amplitude * np.cos(angle)))
    smooth += gauge / (2 * np.pi)
    ordinal = np.rint(smooth - phase)
    return smooth, phase + ordinal


def _transport(raw, offset):
    """Refine the chosen branch from profile transport over 12 native voxels."""
    stack = _profiles(raw, offset, 11)
    ndi.gaussian_filter1d(stack, 0.55, axis=2, output=stack)
    stack -= np.mean(stack, axis=2, keepdims=True)
    edges = []
    confidence = []
    for axis in (0, 1):
        a = stack.swapaxes(axis, 0)
        costs = []
        # Align the depth profiles seen three grid cells apart. The restricted
        # range prevents the matcher moving to a distant high-contrast layer.
        for k in range(-2, 3):
            left = a[:-3, ..., max(-k, 0) : 23 + min(-k, 0)]
            right = a[3:, ..., max(k, 0) : 23 + min(k, 0)]
            z = 2 * (np.arange(left.shape[-1]) - 0.5 * (left.shape[-1] - 1))
            weight = np.exp(-0.5 * (z / 8) ** 2).astype("f4")
            weight /= weight.sum()
            corr = np.einsum("ijk,ijk,k->ij", left, right, weight)
            power = np.einsum("ijk,ijk,k->ij", left, left, weight)
            power += np.einsum("ijk,ijk,k->ij", right, right, weight)
            rho = 2 * ndi.gaussian_filter(corr, 1.6) / (ndi.gaussian_filter(power, 1.6) + 20)
            costs.append(rho)
        scores = np.stack(costs, axis=-1)
        peak = scores.argmax(-1)
        i, j = np.indices(peak.shape)
        mid = scores[i, j, peak]
        low = scores[i, j, np.maximum(peak - 1, 0)]
        high = scores[i, j, np.minimum(peak + 1, 4)]
        sub = 0.5 * (high - low) / np.maximum(2 * mid - low - high, 0.03)
        velocity = (peak - 2 + np.where((peak > 0) & (peak < 4), sub, 0)) * 2 / 3
        # A flat correlation curve carries no motion evidence. Otherwise
        # argmax would systematically choose the most negative displacement.
        velocity[mid - scores.min(axis=2) < 1e-6] = 0

        def distribute(v):
            padded = np.pad(v, ((1, 1), (0, 0)), mode="edge")
            return ndi.uniform_filter1d(padded, 3, axis=0).swapaxes(0, axis).astype("f4")

        edges.append(distribute(velocity))
        confidence.append(distribute(np.clip((mid - 0.05) / 0.75, 0.05, 1)) ** 2)
    return _integrate(*edges, *confidence, 0.00065)


def _anchor(height, cfg):
    """Fit the five integer marks exactly under bilinear chart interpolation."""
    axes = np.asarray(cfg["axes"], dtype=float)
    points = (np.asarray(cfg["marks"], dtype=float) - cfg["center"]) @ axes.T
    ij = (points[:, :2] - cfg["lo"]) / 4
    if ij.shape != (5, 2) or np.any(ij < 0) or np.any(ij > np.asarray(height.shape) - 1):
        raise ValueError("Check the five ZYX marks")
    width = np.median(np.diff(np.sort(ij[:, 1]))) * 0.5
    if width < 1:
        raise ValueError("Separate the transverse marks")
    y, x = np.ogrid[: height.shape[0], : height.shape[1]]

    def kernel(p):
        # A transverse line constrains drift over longer distances in the
        # axial direction, where there are no other measured rows.
        return np.exp(-0.5 * ((0.5 * (y - p[0])) ** 2 + (x - p[1]) ** 2) / width**2)

    def at(v):
        return ndi.map_coordinates(v, ij.T, order=1, mode="nearest")

    mat = np.column_stack([at(kernel(p)) for p in ij])
    weights = np.linalg.solve(mat, points[:, 2] - at(height))
    out = height.astype(float)
    for w, p in zip(weights, ij):
        out += w * kernel(p)
    return out.astype("f4")


def improve(m, d, h, cfg):
    """Return one native height at each supplied chart node. No mesh input."""
    graph = np.asarray(h, dtype="f4")
    shape = tuple((np.asarray(cfg["hi"]) - cfg["lo"]) // 4 + 1)
    if (
        m.shape != (*shape, 65)
        or m.dtype != np.uint8
        or graph.shape != shape
        or not np.isfinite(graph).all()
        or not np.array_equal(d, np.arange(-64, 65, 2))
    ):
        raise ValueError("Expected uint8 M7 samples every two voxels on a four-voxel graph")
    if m.min() == m.max():
        return _anchor(graph, cfg)
    offset = np.zeros_like(graph)
    for i in range(5):
        phase, strength, period = _phase(m, d, offset, graph, 2.8 * 0.8**i)
        smooth, lifted = _lift(phase, strength)
        if i == 4:
            offset = ndi.gaussian_filter(offset + period * lifted, 1.0)
        else:
            update = 0.4 * smooth + 0.6 * lifted
            offset = ndi.gaussian_filter(offset + 0.75 * period * update, 1.25)
            np.clip(offset, -62, 62, out=offset)
    for _ in range(2):
        offset += _transport(m, offset)
    # Only smooth the inferred displacement. Keep the original CT detail.
    offset = ndi.gaussian_filter(offset, (2.0, 2.5))
    # Treat a sublayer disagreement as uncertainty in both estimators.
    # A redescending Gaussian weight releases the CT prior on cycle slips.
    offset *= 1 - 0.30 * np.exp(-0.5 * (offset / 5) ** 2)
    fitted = _anchor(graph + offset, cfg)
    return np.clip(fitted, graph - 64, graph + 64)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--chart", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    cfg = json.loads((args.chart / "mid5.json").read_text())
    with np.load(args.chart / "mchart.npz", allow_pickle=False) as data:
        height = improve(data["p"], data["d"], data["graph"], cfg)
    with args.output.open("xb") as file:
        np.save(file, height, allow_pickle=False)


if __name__ == "__main__":
    main()
