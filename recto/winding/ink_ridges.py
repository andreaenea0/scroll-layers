# SPDX-License-Identifier: MIT
"""First editable sheet from separated Argus ridges on a single native crop."""


def first(chart, scores, seq):
    """Return (seed, mesh) in local ZYX, or None without a supported ridge.

    Inputs are the fine Leaves and ink_hunt.sample outputs. No reader calls.
    Three coarse depth hypotheses compete. The smoothing kernel on the score
    lattice excludes evidence at distances of 32 chart voxels or less.
    Generation and selection of the three hypotheses use all peaks.
    """
    import numpy as np
    from scipy import ndimage as ndi
    from scipy.fft import rfft2, irfft2
    from .ink_hunt import modes, mark, weights
    from .ink_trace import anchored, coarse

    seq = np.asarray(seq)
    if (seq.ndim != 1 or scores.dtype != np.uint8
            or scores.shape != (len(seq), *chart.base.shape[:2])
            or np.any(np.diff(seq) != 1)):
        raise ValueError("Expected contiguous ink_hunt.sample levels")
    # The last row/column in sample() lie just outside the rendered image.
    a = scores[:, :-1, :-1]
    h, w = a.shape[1:]
    mid = a[1:-1]
    k, y, x = np.where((mid >= 27) & (mid > a[:-2]) & (mid >= a[2:])
                       & (a[:-2] != 0) & (a[2:] != 0))
    if not len(k):
        return None
    k += 1
    left, peak, right = (a[k + t, y, x].astype("f4") for t in (-1, 0, 1))
    frac = .5 * (right - left) / (2 * peak - left - right)
    other = k + np.where(frac >= 0, 1, -1)
    # Sample actual rendered positions, including the smoothing in surface().
    axis = chart.ax[2]
    z = np.full(a.shape, np.nan, "f4")
    for level in np.unique(np.r_[k, other]):
        surf = chart.surface(float(4 * seq[level]))
        if surf is not None:
            p, _, ok = surf
            z[level] = np.where(ok[::4, ::4], (p[::4, ::4] - chart.center) @ axis, np.nan)
    depth = z[k, y, x] + np.abs(frac) * (z[other, y, x] - z[k, y, x])
    p = chart.base[y, x] + depth[:, None] * axis
    keep = ((p >= 16) & (p <= 239)).all(axis=1)
    if not keep.any():
        return None
    p, y, x = p[keep], y[keep], x[keep]
    s = (peak[keep] - 1) / 254
    wide = coarse(chart)
    d = wide.coords(p)[1].astype(float)
    mass = weights(p, s)

    # Linear convolution on the pitch-four lattice. Zero inside 32 voxels,
    # a smooth onset to 48, then a broad Gaussian. No wrap between edges.
    r = np.minimum(np.arange(2*h), 2*h - np.arange(2*h))
    c = np.minimum(np.arange(2*w), 2*w - np.arange(2*w))
    radius = 4 * np.hypot(r[:, None], c)
    kernel = rfft2(np.exp(-.5 * (radius / 64)**2)
                   * np.sin(.5 * np.pi * np.clip((radius - 32) / 16, 0, 1))**2)
    best = None
    best_score = -1.
    for level in modes(p, s, d, limit=3):
        seed = mark(wide, level, p, s, d)
        grid = anchored(wide, seed)
        err = (p - grid[2*y, 2*x]) @ axis
        use = np.isfinite(err) & (np.abs(err) <= 6)
        if not use.any():
            continue
        u, v, e = y[use], x[use], err[use]
        m = mass[use] * np.exp(-.5 * (e / 4)**2)
        data = np.zeros((2, 2*h, 2*w))
        np.add.at(data[0], (u, v), m)
        np.add.at(data[1], (u, v), m * e)
        support, moment = irfft2(rfft2(data) * kernel)[:, :h, :w]
        support[support < 1e-8] = 0
        # A unit of evidence at zero displacement shrinks uncertain updates.
        shift = np.clip(moment / (1 + support), -3, 3)
        shift[support == 0] = 0
        move = ndi.map_coordinates(shift, np.indices((2*h, 2*w)) / 2,
                                   order=1, mode="nearest")
        # Preserve the input anchor quad, all holes and the crop boundary.
        fixed = ~np.isfinite(grid).all(-1) | ((grid < 4) | (grid > 251)).any(-1)
        ij = np.floor(wide.coords(seed[None])[0][0] / 2).astype(int)
        fixed[ij[0]:ij[0]+2, ij[1]:ij[1]+2] = True
        height = grid @ axis
        for dim in (0, 1):
            steep = np.abs(np.diff(height, axis=dim)) > 2.4
            view = np.swapaxes(fixed, 0, dim)
            view[:-1] |= np.swapaxes(steep, 0, dim)
            view[1:] |= np.swapaxes(steep, 0, dim)
        move *= np.clip(ndi.distance_transform_edt(~fixed) / 6, 0, 1)
        # The depth step on any previously gentle edge stays <= 3.2.
        slope = max(np.abs(np.diff(move, axis=j)).max() for j in (0, 1))
        move *= .8 / max(.8, slope)
        corroboration = support[u, v] / (1 + support[u, v])
        fit = np.exp(-.5 * ((e - move[2*u, 2*v]) / 3)**2)
        value = float(np.sum(mass[use] * corroboration * fit))
        if value > best_score:
            best_score = value
            best = seed, (grid + move[..., None] * axis).astype("f4")
    return best


if __name__ == "__main__":
    import numpy as np
    from unittest.mock import patch
    from recto.winding.ink_trace import anchored

    class Flat:
        ax = np.eye(3, dtype="f4")
        center = np.full(3, 127.5)
        base = np.stack((*np.indices((65, 65)) * 4, np.full((65, 65), 127.5)), -1)
        allbase = np.stack((*np.indices((256, 256)), np.full((256, 256), 127.5)), -1)

        def coords(self, p):
            return p[:, :2], p[:, 2] - 127.5

        def surface(self, level):
            p = self.allbase + self.ax[2] * level
            return p, None, np.ones((256, 256), bool)

    chart = Flat()
    seq = np.arange(-12, 13)
    a = np.ones((len(seq), 65, 65), dtype="u1")
    a[9, 29:35, 29:35] = 255  # Stronger compact patch, 24 voxels away.
    a[15, 17:22, 30:35] = 150
    a[15, 43:48, 30:35] = 150
    a[16, 43:48, 30:35] = 140
    with patch("recto.winding.ink_trace.coarse", lambda c: c):
        assert first(chart, np.zeros_like(a), seq) is None
        for sign in (-1, 1):
            seed, grid = first(chart, a[::sign], seq)
            original = anchored(chart, seed)
            mask = np.isfinite(original).all(-1)
            np.testing.assert_array_equal(mask, np.isfinite(grid).all(-1))
            assert grid.shape == (128, 128, 3) and grid.dtype == np.float32
            assert np.max(np.abs(grid[mask, 2] - (127.5 + 12 * sign))) <= 4
            assert np.max(np.abs(grid[mask] - original[mask])) > .1
            i, j = np.floor(seed[:2] / 2).astype(int)
            np.testing.assert_array_equal(grid[i:i+2, j:j+2], original[i:i+2, j:j+2])
            assert np.nanmax(np.abs(np.diff(grid[..., 2], axis=0))) < .81
    print("ok")
