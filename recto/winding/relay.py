"""Continue a small seeded CT prediction across overlapping, moving windows.

All functions operate on (row, column, depth) arrays. A row is a transverse
step, a column follows the original guide. Heights are offsets on the last
axis. There is no label, instance ID or coordinate system in the interface.
"""

import numpy as np
from scipy import ndimage as ndi


def profile(stack, anchor):
    """Propagate a provisional profile using normalized 13-voxel patches.

    Each candidate must agree both with the initial appearance and with the
    preceding row. Smooth evidence across the guide before subpixel refinement.
    """
    n, c, d = stack.shape
    middle = n // 2
    z = d // 2
    x = np.arange(c)
    data = np.lib.stride_tricks.sliding_window_view(np.nan_to_num(stack), 13, axis=-1).copy()
    data -= data.mean(-1, keepdims=True)
    data /= np.sqrt((data**2).sum(-1, keepdims=True) + 0.01)

    def patches(k, depth):
        return data[k, x, (depth + z - 6).clip(0, d - 13)]

    u = np.zeros((n, c))
    template = patches(middle, np.rint(anchor).astype(int))
    u[middle] = anchor
    delta = np.arange(-4, 5)
    for way in [-1, 1]:
        a = template
        for r in range(middle + way, n if way > 0 else -1, way):
            previous = u[r - way]
            pos = np.rint(previous[:, None]) + delta
            pv = pos.astype(int) + z - 6
            b = data[r, x[:, None], pv.clip(0, d - 13)]
            similarity = np.einsum("ijk,ik->ij", b, 0.85 * a + 0.15 * template)
            score = similarity - 0.018 * (pos - previous[:, None]) ** 2
            score = ndi.gaussian_filter1d(score, 0.74, axis=0)
            score[abs(pos) > 24] = -20
            j = score.argmax(1)
            fl, fc, fr = [score[x, (j + t).clip(0, len(delta) - 1)] for t in [-1, 0, 1]]
            raw = pos[x, j] + np.clip(
                0.5 * (fr - fl) / np.maximum(2 * fc - fr - fl, 1e-4), -0.49, 0.49
            )
            u[r] = ndi.gaussian_filter1d(raw, 0.74).clip(-24, 24)
            a = patches(r, np.rint(u[r]).astype(int))
    return u


def continue_rows(image, initial, predictor, *, observe=None):
    """Continue a 25-row estimate in 20-voxel steps with a 2-voxel row pitch.

    image contains a wide CT slab, including a 34-voxel margin beyond each
    allowable height. The callable takes (local_slab, seed, profile) and
    returns signed heights on the 25-row window. All coordinates remain on
    the original rays. Unsupported extrapolation stops instead of inventing
    a new guide at the CT boundary.
    """
    image = np.asarray(image)
    if image.ndim != 3:
        raise ValueError("Expected rows, columns, depth")
    n, c, d = image.shape
    mid = n // 2
    limit = 2 * mid
    if n % 2 != 1 or mid < 12 or d % 2 != 1 or d < 2 * (limit + 34) + 1:
        raise ValueError("Check odd window sizes and depth padding")
    if np.shape(initial) != (25, c) or not np.isfinite(initial).all():
        raise ValueError("Expected finite 25-row initial heights")
    filled = np.full((n, c), np.nan)
    filled[mid - 12 : mid + 13] = initial
    if mid == 12:
        return filled
    positions = np.arange(c)
    for direction in [-1, 1]:
        last = mid - 12
        for off in [*range(10, last, 10), last]:
            k = mid + direction * off
            a = filled[k]
            # Do not rotate or resample the grid between overlapping windows.
            # Only the depth origin of each column follows the new guide.
            shift = np.rint(ndi.gaussian_filter1d(a, 1.5)).astype(int)
            shift = shift.clip(-limit, limit)
            loc = d // 2 + shift[:, None] + np.arange(-34, 35)
            slab = image[k - 12 : k + 13, positions[:, None], loc]
            if not np.isfinite(slab[12, :, 34]).any():
                break
            seed = (a - shift).clip(-8, 8)
            init = profile(slab, seed)
            y = predictor(slab, seed, init)
            if np.shape(y) != (25, c) or not np.isfinite(y).all():
                raise ValueError("Invalid prediction")
            nxt = y + shift
            if observe is not None:
                observe(k, direction, nxt)
            for j in range(1, 13):
                filled[k + direction * j] = nxt[12 + direction * j]
    return np.clip(filled, -limit, limit)


def soft_peak(score, valid, seed):
    """Take a tempered local posterior mean while keeping disjoint peaks separate."""
    n = score.shape[-1] // 2
    dep = np.arange(2 * n + 1) - n
    score = np.where(valid, score, -100.0)
    peak = score.argmax(-1)
    # Keep the six-voxel isolated jump repair of the comparison method.
    m = ndi.median_filter(peak, 3, mode="nearest")
    live = np.abs(peak - m) > 6
    supp = (abs(dep + n - m[live, None]) <= 3) & valid[live]
    best = np.where(supp, score[live], -np.inf).argmax(-1)
    peak[live] = np.where(supp.any(-1), best, peak[live])
    a, b = np.indices(peak.shape)
    height = np.arange(-2, 3)[None, None] + peak[..., None]
    close = score[a[..., None], b[..., None], height.clip(0, 2 * n)]
    close[(height < 0) | (height > 2 * n)] = -100.0
    weights = np.exp((close - close.max(-1, keepdims=True)) * 8.0)
    q = (weights * (height - n)).sum(-1) / weights.sum(-1)
    q[len(q) // 2] = seed
    return q


def contact_price(other, target, proposal):
    """Penalize likely contacts more near a locally disputed target.

    A distinct remote second sheet and a competitor also plausible at the
    proposed depth have different implications for a local continuation.
    """
    idx = (np.rint(proposal).astype(int) + target.shape[-1] // 2).clip(0, target.shape[-1] - 1)
    u, w = np.indices(proposal.shape)
    a = other[u, w, idx]
    y = target[u, w, idx]
    hot = ndi.gaussian_filter(a, 1.8)
    cold = ndi.gaussian_filter(1.0 - y, 1.8)
    distance = np.abs(np.arange(target.shape[-1]) - target.shape[-1] // 2 - proposal[..., None])
    crowd = ndi.gaussian_filter((other * (distance < 8)).max(-1), 2)
    around = ndi.gaussian_filter((other * (distance > 7)).max(-1), 2)
    risk = (0.25 * a + 0.5 * hot + 0.25 * cold) * (0.4 + crowd) / (0.2 + 0.8 * around)
    return 3 + 65 * np.clip((risk - 0.085 * 0.45) / (0.085 * 1.1), 0, 1)
