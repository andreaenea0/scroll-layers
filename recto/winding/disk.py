"""Follow a local sheet from one XYZ point in a 3D M7 probability volume."""

import numpy as np
from scipy import ndimage as ndi
from scipy.fft import dctn, idctn

from .front import component, fit, smooth


def tangent(block, ctr):
    """Use a 33-cube structure tensor as in Vesuvius Seed Surface for the common frame."""
    xyz = np.rint(ctr).astype(int)
    if np.any(xyz < 16) or np.any(xyz + 16 >= block.shape[::-1]):
        raise ValueError("Check seed location")
    cube = block[tuple(slice(q - 16, q + 17) for q in xyz[::-1])].astype("f4")
    derivatives = np.gradient(ndi.gaussian_filter(cube, 1.4))
    gradients = np.ascontiguousarray(np.column_stack([a.ravel() for a in derivatives[::-1]]))
    normal = np.linalg.eigh(gradients.T @ gradients)[1][:, -1]
    normal *= 1 if normal[abs(normal).argmax()] >= 0 else -1
    pole = np.eye(3)[2 if abs(normal[2]) < 0.9 else 1]
    x = np.cross(pole, normal)
    x /= np.linalg.norm(x)
    return np.stack((x, np.cross(normal, x), normal))


def profiles(block, ctr, axes, radius=120, half=78):
    """Trilinearly resample a ZYX block on parallel two-voxel lines."""
    mid = radius // 2
    transform = (axes[[1, 0, 2], ::-1] * np.array([[2], [2], [1]])).T
    return ndi.affine_transform(
        block,
        transform,
        offset=ctr[::-1] - transform @ [mid, mid, half],
        output_shape=(mid * 2 + 1, mid * 2 + 1, half * 2 + 1),
        order=1,
        cval=0.0,
        prefilter=False,
    )


def integrate(sy, sx, stiffness=0.6):
    """Integrate edge slopes with a Laplacian penalty by a Neumann cosine expansion."""
    rhs = np.zeros_like(sy, dtype="f8")
    y = (sy[:-1] + sy[1:]) * 0.5
    x = (sx[:, :-1] + sx[:, 1:]) * 0.5
    rhs[1:] += y
    rhs[:-1] -= y
    rhs[:, 1:] += x
    rhs[:, :-1] -= x
    h, w = rhs.shape
    dy = 4 * np.sin(np.arange(h) * np.pi / (2 * h)) ** 2
    dx = 4 * np.sin(np.arange(w) * np.pi / (2 * w)) ** 2
    freq = dy[:, None] + dx[None, :]
    freq[0, 0] = 1.0
    z = idctn(dctn(rhs, norm="ortho") / (freq * (1.0 + stiffness * freq)), norm="ortho")
    return z - z[h // 2, w // 2]


def orientation(field, radius=4.0, depth=8.0, soft=1.6):
    """Three power iterations on a smoothed 3D gradient tensor in slope coordinates."""
    g = ndi.gaussian_filter(field.astype("f4") / 255, (soft * 0.5, soft * 0.5, soft))
    y, x, z = np.gradient(g, 2.0, 2.0, 1.0)

    def avg(a):
        return ndi.gaussian_filter(a, (0.5 * radius, 0.5 * radius, depth), truncate=2.7)

    zz = avg(z * z)
    yz, xz = avg(y * z), avg(x * z)
    yy, xx, xy = avg(y * y), avg(x * x), avg(y * x)
    ay, ax = -yz / (zz + 0.000005), -xz / (zz + 0.000005)
    for k in range(3):
        div = np.maximum(zz - ay * yz - ax * xz, 1.0e-6)
        ay, ax = (
            np.clip((-yz + ay * yy + ax * xy) / div, -1.7, 1.7),
            np.clip((-xz + ay * xy + ax * xx) / div, -1.7, 1.7),
        )
    return 2 * ay, 2 * ax


def follow(slopes):
    h, w, d = slopes[0].shape
    grid = np.indices((h, w), dtype="f8")
    z = np.zeros((h, w))
    for j in range(6):
        pos = np.concatenate([grid, np.clip(z + d // 2, 0, d - 1)[None]])
        dy, dx = [ndi.map_coordinates(a, pos, order=1) for a in slopes]
        z = integrate(dy, dx)
    return z


def centered(pos, z, valid):
    """Use the line trace to adjust depth where the two independent estimates agree."""
    for rate in (0.45, 0.30):
        diff = pos - z
        delta = np.where(valid & (np.abs(diff) < 5.0), diff, 0.0)
        corr = ndi.gaussian_filter(delta, 4.0)
        z = z + rate * corr
    return z


def mask_disk(z, valid):
    y, x = np.indices(z.shape)
    mid = z.shape[0] // 2
    ok = valid & ((x - mid) ** 2 + (y - mid) ** 2 <= 60**2)
    for d in (0, 1):
        m = np.swapaxes(ok, 0, d)
        edges = (np.abs(np.diff(z, axis=d)) > 5.0).swapaxes(0, d) & m[1:] & m[:-1]
        m[1:][edges] = False
        m[:-1][edges] = False
    return component(ok, 6)


def predict(block, ctr, axes=None):
    """Use only the M7 cube and its seed. A shared orthonormal frame can be supplied."""
    if axes is None:
        axes = tangent(block, ctr)
    field = profiles(block, ctr, axes)
    half = field.shape[-1] // 2
    depth, support, _ = fit(field, half)
    tracked = smooth(depth - half, support > 0)
    prior = follow(orientation(field))
    estimate = centered(tracked, prior, support > 0)
    valid = (support > 0) & (np.abs(estimate) < 74.0) & (np.abs(tracked - estimate) <= 14.0)
    ok = mask_disk(estimate, valid)
    return axes, estimate, ok, tracked, support


def grid(seed, axes, estimate, ok):
    y, x = np.indices(estimate.shape)
    delta = np.stack((2 * (x - x.shape[1] // 2), 2 * (y - y.shape[0] // 2), estimate), axis=-1)
    return np.where(ok[..., None], seed + delta @ axes, -1.0).astype("<f4")
