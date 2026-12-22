# SPDX-License-Identifier: MIT
"""Follow local CT normals on an existing Ink Tie grid while fixing all marks."""
import numpy as np
from scipy import ndimage as ndi
from scipy.fft import dctn, idctn

from . import ink_span as span, ink_tie as tie


def tensor(raw):
    """Average all 64 gradient products in each 4³ cell before eigendecomposition."""
    if raw.shape != (256,)*3 or raw.dtype != np.uint8:
        raise ValueError("Expected a native 256 cube")
    a = ndi.gaussian_filter(raw.astype("f"), 1.2, mode="nearest")
    g = np.gradient(a)
    out = np.empty((64, 64, 64, 6), "f")
    for k, (i, j) in enumerate(zip(*np.triu_indices(3))):
        out[..., k] = (g[i]*g[j]).reshape((64, 4)*3).mean((1, 3, 5))
    return out


def pack(obj, get_tensor):
    """Use one field across overlapping tiles. Blending precedes smoothing."""
    shape = tuple(obj.size // 4)
    vol = np.zeros((*shape, 6), "f")
    mass = np.zeros(shape, "f")
    loc = np.moveaxis(np.indices((64,)*3, dtype="f"), 0, -1) * 4 + 1.5
    win = span.weight(loc)
    for i, start in enumerate(obj.starts):
        pos = tuple(slice(k, k + 64) for k in start // 4)
        vol[pos] += win[..., None] * get_tensor(i)
        mass[pos] += win
    vol /= np.maximum(mass[..., None], 1e-8)
    return vol


def normals(obj, vol, blur):
    shape = tuple(obj.size // 8)
    m = np.zeros((*shape, 3, 3), "f")
    for k, (i, j) in enumerate(zip(*np.triu_indices(3))):
        x = ndi.gaussian_filter(vol[..., k], blur / 4, mode="nearest")
        x = x.reshape(tuple(t for size in shape for t in (size, 2))).mean((1, 3, 5))
        m[..., i, j] = m[..., j, i] = x
    u = np.linalg.eigh(m)[1]
    y = (u[..., -1] @ obj.ax.T).astype("f")
    return np.where((y[..., 2] < 0)[..., None], -y, y)


def inverse(shape):
    """Solve (L + 0.5 L² + 4e-6 I)x = b using the free-boundary grid Laplacian L."""
    u, v = [4*np.sin(np.arange(n)*np.pi/(2*n))**2 for n in shape]
    d = u[:, None] + v
    scale = 4e-6 + d*(1 + 0.5*d)

    def apply(x):
        return idctn(dctn(x, norm="ortho") / scale, norm="ortho")

    return apply


def projector(shape, seeds, inv, width):
    """Interpolate corrections from marks using broad and localized kernels."""
    y, x = np.indices(shape)

    def basis(s):
        # Adjoint of triangular sampling at the mark.
        delta = np.zeros(shape)
        i, j = np.floor(s).astype(int)
        a, b = s - (i, j)
        delta[i, j] = 1 - max(a, b)
        delta[i+1, j] = max(a-b, 0)
        delta[i, j+1] = max(b-a, 0)
        delta[i+1, j+1] = min(a, b)
        g = inv(delta)
        g -= g.mean()
        g /= max(g.max(), 1e-8)
        return np.exp(-((y-s[0])**2 + (x-s[1])**2) / width**2) + 0.125*g

    b = np.stack([basis(s) for s in seeds], axis=-1)
    b = np.concatenate((b, np.ones((*shape, 1))), axis=-1)
    # Reproduce constant errors exactly. The kernel weights sum to zero.
    a = np.vstack([np.column_stack([tie.sample(c, seeds) for c in np.moveaxis(b, 2, 0)]),
                   np.r_[np.ones(len(seeds)), 0]])
    if np.linalg.cond(a) > 1e8:
        raise ValueError("Ill-conditioned correction. Spread the marks apart.")

    def pin(s):
        c = np.linalg.solve(a, np.r_[tie.sample(s, seeds), 0])
        return s - b @ c

    return pin


def correction(obj, mesh, marks, vol):
    # Four native voxels between sites on the integration grid.
    seeds = tie.chart(obj, marks)[1] / 2
    p = mesh[::2, ::2].astype(float)
    good = np.isfinite(p).all(-1)
    dx, dy = np.gradient((p-obj.center) @ obj.ax[2], 4)
    valid = np.isfinite(dx+dy)
    if not valid.any() or np.any(np.floor(seeds) >= np.array(good.shape) - 1):
        raise ValueError("A mark or the sheet is too close to the chart boundary")
    # Use broad regularization on nearly flat patches and less on sharp bends.
    slope = float(np.sqrt(np.minimum(dx[valid]**2 + dy[valid]**2, 1).mean()))
    slope = float(np.clip(slope, 0.05, 0.80))
    field = normals(obj, vol, np.clip(2/slope, 8, 14))
    base = np.nan_to_num(p)
    height = (base - obj.center) @ obj.ax[2]
    inv = inverse(height.shape)
    pin = projector(height.shape, seeds, inv, 8/slope)
    r = np.zeros_like(height)
    for _ in range(5):
        xyz = base + r[..., None] * obj.ax[2]
        loc = np.moveaxis((xyz - 3.5)/8, -1, 0)
        v = np.stack([ndi.map_coordinates(field[..., j], loc, order=1, mode="nearest")
                      for j in range(3)], axis=2)
        b = np.zeros_like(r)
        for k in range(2):
            u, h, ok, f = (np.swapaxes(a, k, 0) for a in (v, height, good, b))
            d = -4*(u[1:, :, k] + u[:-1, :, k]) / np.maximum(u[1:, :, 2] + u[:-1, :, 2], 0.80)
            delta = np.where(ok[1:] & ok[:-1], d - np.diff(h, axis=0), 0)
            f[1:] += delta
            f[:-1] -= delta
        r += 0.8 * (pin(inv(b)) - r)
    return r * min(1., 3*slope), slope


def refine(obj, mesh, marks, vol):
    """Update height, fix the full-resolution marks again and check connectivity."""
    delta, slope = correction(obj, mesh, marks, vol)
    uvh, seeds, uv = tie.chart(obj, marks)
    height = (mesh.astype(float) - obj.center) @ obj.ax[2]
    valid = np.isfinite(height)
    xy = np.indices(height.shape, dtype=float) * 0.5
    corrected = np.nan_to_num(height) + ndi.map_coordinates(delta, xy, order=3, mode="nearest")
    out = tie.enforce(corrected, seeds, uvh[:, 2])
    moved = tie.connect(obj, obj.center + uv @ obj.ax[:2], out, valid, seeds, marks)
    shift = abs(out - height)[valid & np.isfinite(moved).all(-1)]
    info = dict(slope=slope, max_shift=float(shift.max()), p95_shift=float(np.percentile(shift, 95)))
    return moved, info
