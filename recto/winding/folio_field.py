"""Sample native CT gradients for paired-contour tracing on a bounded scan window."""

from collections import deque
import cv2
import numpy as np
from scipy import ndimage as ndi


def unit(p):
    return p / np.maximum(np.linalg.norm(p, axis=-1, keepdims=True), 1.0e-6)


def normal(xy):
    dx = np.gradient(xy, axis=1)
    return unit(np.stack([dx[..., 1], -dx[..., 0]], -1))


class Window:
    """Lazy ZYX input. Expose XY in local coordinates and Z in scan coordinates."""

    def __init__(self, source, points, zs, rectangle=None, slab=24):
        # Bound coordinates by ordered guide points with a margin for curvature.
        self.volume = source
        self.zs = zs
        dims = np.array(source.shape[1:][::-1])
        if rectangle is None:
            self.lo = np.maximum(0, (np.floor(points.min((0, 1)) - 160).astype(int) // 128) * 128)
            self.hi = np.minimum(
                dims - dims % 4, (np.ceil(points.max((0, 1)) + 160).astype(int) // 128 + 1) * 128
            )
        else:
            self.lo, self.hi = np.array(rectangle, dtype=int).reshape(2, 2)
        if (
            np.any(self.lo < 0)
            or np.any(self.hi > dims)
            or np.any((self.hi - self.lo) % 4)
            or np.any(points < self.lo + 12)
            or np.any(points >= self.hi - 12)
        ):
            raise ValueError(
                "Check XY window, its size must be divisible by 4 and contain the guides with a margin"
            )
        self.start = int((zs[0] - 32) // 4 * 4)
        self.stop = int((zs[-1] + 35) // 4 * 4)
        if self.start < 0 or self.stop > source.shape[0]:
            raise ValueError("Leave a 32 voxel CT margin at both ends of the interval")
        self.slab = slab
        self.at = -1
        self.held = None

    def read(self, z):
        z = int(z)
        if self.held is None or not self.at <= z < self.at + len(self.held):
            self.held = None
            self.at = z
            x, y = self.lo
            w, h = self.hi
            self.held = np.asarray(self.volume[z : min(self.stop, z + self.slab), y:h, x:w])
            if self.held.dtype != np.uint8 or self.held.shape[1:] != (h - y, w - x):
                raise ValueError("Expected uint8 ZYX")
        return self.held[z - self.at]

    def edge(self, z, sigma=1.6, blur=12.0):
        """Double-angle tangent field on a marked plane."""
        stack = np.stack([self.read(z + i) for i in range(-13, 14)])
        parts = None
        for dz in range(-10, 11, 2):
            here = np.zeros_like(stack[0], dtype=np.float32)
            for t in range(-3, 4):
                here += stack[dz + t + 13] * np.float32(np.exp(-0.5 * (t / sigma) ** 2))
            img = cv2.GaussianBlur(here, (0, 0), sigma)
            dx = cv2.Sobel(img, cv2.CV_32F, 1, 0)
            dy = cv2.Sobel(img, cv2.CV_32F, 0, 1)
            update = np.array([dx * dx, dy * dy, dx * dy]) * np.float32(
                np.exp(-0.5 * (dz / 6) ** 2)
            )
            if parts is None:
                parts = update
            else:
                parts += update
        xx, yy, xy = [cv2.GaussianBlur(t, (0, 0), blur) for t in parts]
        total = xx + yy + 1.0e-3
        return np.stack([(yy - xx) / total, (-2 * xy) / total], axis=-1)

    def profiles(self, xy):
        """Normal profiles at each grid vertex. Sample strictly in the XY plane."""
        n = normal(ndi.gaussian_filter1d(xy, 2, axis=1))
        pitch = np.arange(-16, 17, dtype="f")
        view = []
        for z, p, v in zip(self.zs, xy, n, strict=True):
            loc = p[:, None] + pitch[None, :, None] * v[:, None]
            view.append(
                cv2.remap(self.read(z), loc.astype("f"), None, cv2.INTER_LINEAR).astype("f")
            )
        self.held = None
        return np.stack(view), n


def moments(scan, sig=1.65):
    """Two interlaced derivative sample phases per four-voxel cell."""
    pad = int(sig * 3 + 0.5)
    x = np.arange(-pad, pad + 1)
    g = np.exp(-0.5 * (x / sig) ** 2)
    g = (g / g.sum()).astype("f")
    d = g * x.astype("f") / (sig * sig)
    buff = deque()
    for z in range(scan.start + 1 - pad, scan.stop + pad):
        f = scan.read(min(scan.stop - 1, max(z, scan.start)))
        val = np.empty((2, 3, f.shape[0] // 4, f.shape[1] // 4), "f")
        for k, (a, b) in enumerate([(d, g), (g, d), (g, g)]):
            im = cv2.sepFilter2D(f, cv2.CV_32F, a, b)
            val[0, k] = im[1::4, 1::4]
            val[1, k] = im[2::4, 2::4]
        buff.append(val)
        if len(buff) < len(g):
            continue
        point = z - pad - scan.start
        if point % 4 in [1, 2]:
            group = point % 4 - 1
            q = np.stack([m[group] for m in buff])
            x, y = (g @ q[:, :2].reshape(len(g), -1)).reshape(2, *q.shape[-2:])
            h = (d @ q[:, 2].reshape(len(d), -1)).reshape(x.shape)
            M = np.stack([x * x, y * y, h * h, x * y, x * h, y * h])
            if not group:
                previous = M
            else:
                yield previous + M
        buff.popleft()
    scan.held = None


def principal(m):
    """Power iteration with a coherence and signal-strength weight."""
    xx, yy, zz, xy, xz, yz = m
    z = (zz > xx) & (zz > yy)
    y = ~z & (yy > xx)
    x = (~z & ~y).astype("f")
    z = z.astype("f")
    y = y.astype("f")
    for _ in range(7):
        x, y, z = xx * x + xy * y + xz * z, xy * x + yy * y + yz * z, xz * x + yz * y + zz * z
        norm = np.maximum(np.sqrt(x * x + y * y + z * z), 1.0e-10)
        x /= norm
        y /= norm
        z /= norm
    power = xx + yy + zz
    c = np.clip((norm / (power + 0.001) - 0.4) * 2.1, 0.0, 1.0) * np.clip(power / 5, 0.0, 1.0)
    # Signed, quantized projectors avoid choosing a global direction for the normal.
    out = np.empty((*x.shape, 6), "u1")
    for k, val in enumerate([x * x, y * y, z * z, x * y, x * z, y * z]):
        out[..., k] = np.rint(val * c * 125) + 127
    return out


def field(scan):
    """Stream blocks with their full halo. Keep only the quantized pooled field."""
    depth = (scan.stop - scan.start) // 4
    cols, rows = (scan.hi - scan.lo) // 4
    it = moments(scan)
    vec = np.empty((depth, rows, cols, 6), "u1")
    frames = {}
    for i in range(0, depth, 8):
        j = min(i + 8, depth)
        l, h = max(i - 8, 0), min(j + 8, depth)
        frames = {k: v for k, v in frames.items() if k >= l}
        for k in range(l, h):
            if k not in frames:
                frames[k] = next(it)
        z = (np.arange(i, j)[:, None] - np.arange(l, h)[None, :]) / 2.0
        w = np.exp(-0.5 * z * z) * (np.abs(z) <= 4.0)
        w = (w / w.sum(axis=1, keepdims=True)).astype("f")
        m = np.empty((6, j - i, rows, cols), "f")
        for k in range(6):
            v = np.stack([frames[n][k] for n in range(l, h)])
            pooled = w @ v.reshape(h - l, -1)
            for index, im in enumerate(pooled.reshape(j - i, rows, cols)):
                m[k, index] = cv2.GaussianBlur(im, (0, 0), 2)
        vec[i:j] = principal(m)
    scan.held = None
    return vec


def sample(vol, z0, zs, points, guess):
    """Project the current outward direction onto the local dominant normal."""
    x, y = points.transpose(2, 0, 1) / 4 - 0.5
    k = (zs - z0) / 4 - 0.5
    sampled = np.empty((*x.shape, 6), "f")
    for i, f in enumerate(k):
        j = int(np.floor(f))

        def get(a):
            return cv2.remap(vol[a], x[i : i + 1], y[i : i + 1], cv2.INTER_LINEAR).astype("f")

        sampled[i] = get(j) * (1 - (f - j)) + get(j + 1) * (f - j) - 127.0
    xx, yy, zz, xy, xz, yz = sampled.transpose(2, 0, 1) / 125.0
    a, b = guess.transpose(2, 0, 1)
    dx, dy, dz = (xx * a + xy * b), (xy * a + yy * b), (xz * a + yz * b)
    den = a * dx + b * dy
    return np.stack((dx, dy, dz), axis=-1) / np.maximum(den, 0.22)[..., None]
