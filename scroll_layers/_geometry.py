"""Shared geometry. Arrays have shape (advance, across, XYZ), in voxels."""

import numpy as np
from scipy import ndimage as ndi
from scipy.interpolate import CubicSpline


def unit(x):
    return x / np.maximum(np.linalg.norm(x, axis=-1, keepdims=True), 1.e-10)


def dot(a, b):
    return np.einsum("...i,...i->...", a, b)


def orthogonal(v, tangent):
    return unit(v - tangent * dot(v, tangent)[..., None])


def blur(x, sigma, axis=0):
    return ndi.gaussian_filter1d(x, sigma, axis=axis, mode="nearest", truncate=3.)


def spatial(x, sigma):
    return blur(blur(x, sigma), sigma, 1)


def tangent(curve, sigma):
    return unit(blur(np.gradient(curve, axis=0), sigma))


def normal(grid, sigma):
    down, right = np.gradient(grid, axis=(0, 1))
    u, v = unit(spatial(down, sigma)), unit(spatial(right, sigma))
    return unit(np.cross(u, v))


def sample(volume, xyz):
    return ndi.map_coordinates(
        volume, np.moveaxis(xyz[..., ::-1], -1, 0), order=1, mode="constant",
        cval=0., prefilter=False, output=np.float32,
    )


def initial_line(seed, advance):
    """Interpolate to 4-voxel pitch, preserving the given seven samples."""
    index = np.arange(7)
    s = np.linspace(0, 6, 91)
    curve = CubicSpline(index, seed, bc_type="natural")(s)
    direction = CubicSpline(index, blur(unit(advance), .66), bc_type="natural")(s)
    curve[::15] = seed
    return curve, orthogonal(direction, tangent(curve, 2.2))


def export_grid(grid):
    """Pitch 4 x 4 to pitch 10 across, 20 forward."""
    x = np.arange(grid.shape[1])
    dest = np.linspace(0, len(x)-1, 37)
    return CubicSpline(x, grid[::5], axis=1)(dest)


def export_field(field):
    """Bilinear resampling at the output grid's vertex positions."""
    ij = np.meshgrid(np.arange(13)*5., np.arange(37)*2.5, indexing="ij")
    return ndi.map_coordinates(field, ij, order=1, mode="nearest")


def quadrilaterals(valid):
    return valid[:-1, :-1] & valid[:-1, 1:] & valid[1:, :-1] & valid[1:, 1:]


def regular_faces(grid):
    """All four corner Jacobians must point in the same direction.

    Use a positive area floor and bound all six distances within a face.
    """
    p, q = grid[:-1, :-1], grid[1:, :-1]
    r, s = grid[:-1, 1:], grid[1:, 1:]
    down, right = (q-p, s-r), (r-p, s-q)
    n = unit(np.cross(sum(down), sum(right)))
    valid = np.ones(n.shape[:2], dtype=bool)
    for u in down:
        for v in right:
            valid &= dot(n, np.cross(u, v)) > 20.
    for d in (*down, *right, s-p, q-r):
        valid &= dot(d, d) < 54.**2
    return valid


def consistent_faces(grid):
    """Veto local foldbacks where two regular neighbors face opposite ways."""
    regular = regular_faces(grid)
    normals = np.cross(grid[1:, 1:]-grid[:-1, :-1], grid[1:, :-1]-grid[:-1, 1:])
    ok = regular.copy()
    for axis in (0, 1):
        a, b = (np.s_[:-1, :], np.s_[1:, :]) if axis == 0 else (np.s_[:, :-1], np.s_[:, 1:])
        reversed_pair = regular[a] & regular[b] & (dot(normals[a], normals[b]) <= 0.)
        ok[a] &= ~reversed_pair
        ok[b] &= ~reversed_pair
    return ok


def connected(grid, accepted):
    """Keep faces connected by an edge to row zero. Remove isolated vertices."""
    regular = consistent_faces(grid)
    use = accepted.copy()
    use[0] = True
    use[1:, 1:] &= regular
    use[1:, :-1] &= regular
    component, n = ndi.label(quadrilaterals(use))
    anchored = np.zeros(n+1, dtype=bool)
    anchored[component[0]] = True
    anchored[0] = False
    face = anchored[component]
    kept = np.zeros_like(use)
    for y in range(2):
        for x in range(2):
            kept[y:y+face.shape[0], x:x+face.shape[1]] |= face
    kept[0] = True
    return kept
