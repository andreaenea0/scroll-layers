"""Reconstruct a sheet from a grid of corresponding native XYZ landmarks.

Replace every interpolated guide line twice, once from each orthogonal
family. At a row of clicks the first sweep along columns has the missing
degrees of freedom. Exchange its estimates with the row solver and let the
CT refine the remaining offsets. Only a supplied intersection stays fixed.
"""
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy import ndimage as ndi

from ._bridge import bridge
from ._geometry import consistent_faces, dot, quadrilaterals
from ._patch import _keys, _Reject
from ._registration import register
from .span import Span, _bands, _index, _tiles, _touch, _window
from .trace import _evidence
from .volume import PublicScan, _check_shape


@dataclass(frozen=True)
class Lattice:
    """Corresponding landmarks on one side of one winding, ordered both ways."""
    rows: np.ndarray
    cols: np.ndarray
    xyz: np.ndarray

    def __post_init__(self):
        rows = _index(self.rows, "rows", 192, (3, 12))
        cols = _index(self.cols, "cols", 192, (3, 12))
        if min(rows[-1]-rows[0], cols[-1]-cols[0]) < 6:
            raise ValueError("Provide at least 120 voxels along each grid axis")
        p = np.asarray(self.xyz)
        if p.shape != (len(rows), len(cols), 3) or p.dtype.kind not in "iuf":
            raise ValueError("Expected len(rows) by len(cols) by 3 XYZ coordinates")
        p = p.astype(float)
        if not np.isfinite(p).all() or p.min() < 0. or p.max() > 2**30:
            raise ValueError("Invalid native XYZ coordinates")
        sites = p.astype("<f4").reshape(-1, 3)
        if len(np.unique(sites, axis=0)) != len(sites):
            raise ValueError("Two landmarks coincide")
        for axis, step in enumerate((np.diff(rows)[:, None], np.diff(cols)[None, :])):
            chord = np.linalg.norm(np.diff(p, axis=axis), axis=-1)
            if np.any((chord < step*4.) | (chord > step*34.)):
                raise ValueError("Check lattice spacing and landmark correspondence")
        for field, a in (("rows", rows), ("cols", cols), ("xyz", p)):
            a.setflags(write=False)
            object.__setattr__(self, field, a)

    @property
    def shape(self):
        return tuple(int(k[-1]-k[0]+1) for k in (self.rows, self.cols))

    def record(self):
        return dict(rows=self.rows.tolist(), cols=self.cols.tolist(), xyz=self.xyz.tolist())

    def digest(self):
        raw = json.dumps(self.record(), sort_keys=True, separators=(",", ":"), allow_nan=False)
        return hashlib.sha256(raw.encode()).hexdigest()

    @classmethod
    def read(cls, path):
        data = json.loads(Path(path).read_bytes())
        return cls(data["rows"], data["cols"], data["xyz"])


def _sweep(scan, rows, cols, marks, phase, windows):
    """Run a complete family of guide gaps. Only the final grid is exported."""
    shape = np.array(scan.shape)
    h, w = int(rows[-1])+1, int(cols[-1])+1
    grid, prior = np.empty((h, w, 3)), np.empty((h, w, 3))
    risk = np.zeros((h, w))
    data = SimpleNamespace(rows=rows, cols=cols, xyz=marks)
    for a, b, band in _bands(data):
        counts = np.zeros(w)
        grid[a:b+1] = 0.
        prior[a:b+1] = 0.
        for left, right, base, part, keys in _tiles(band, shape):
            win = _window(scan, keys)
            stages, _, spread, _ = bridge(win.image, part-win.origin, fit="register")
            section = np.s_[a:b+1, left:right+1]
            interior = np.s_[:, left-base:right-base+1]
            grid[section] += stages["solution"][interior]+win.origin
            prior[section] += stages["spline"][interior]+win.origin
            risk[section] = np.maximum(risk[section], spread[interior])
            counts[left:right+1] += 1
            windows.append(dict(phase=phase, rows=[a, b], cols=[left, right],
                                blocks=len(keys), ct_sha256=win.sha256))
            del win, stages
        if not counts.all():
            raise ArithmeticError("Uncovered lattice strip")
        grid[a:b+1] /= counts[None, :, None]
        prior[a:b+1] /= counts[None, :, None]
    grid[np.ix_(rows, cols)] = marks
    return grid, prior, risk


def _distance(lines):
    t = np.arange(lines[-1]+1)
    return np.min(np.abs(t[:, None]-lines[None]), axis=1)


def _cross(scan, g, windows):
    rows, cols = g.rows-g.rows[0], g.cols-g.cols[0]
    h, w = g.shape
    u, v = _distance(rows)[:, None], _distance(cols)[None]
    first, prior, qa = _sweep(scan, rows, cols, g.xyz, "row", windows)
    other, transposed, qb = _sweep(scan, cols, rows, g.xyz.transpose(1, 0, 2),
                                   "column", windows)
    if np.max(np.abs(prior-transposed.transpose(1, 0, 2))) > .01:
        raise ArithmeticError("Incompatible spline geometries")
    second = other.transpose(1, 0, 2)
    # The walk across a row can replace its interpolated, unobserved values.
    initial_weight = ((u+.25)/(u+v+.5))[..., None]
    first_blend = first*initial_weight+second*(1.-initial_weight)
    a, _, ra = _sweep(scan, rows, np.arange(w), second.astype("<f4")[rows].astype(float),
                      "cross-row", windows)
    b, _, rb = _sweep(scan, cols, np.arange(h),
                      first.astype("<f4")[:, cols].transpose(1, 0, 2).astype(float),
                      "cross-column", windows)
    b = b.transpose(1, 0, 2)
    # On a second pass the boundary has now been estimated from both ends.
    weight = ((u+.7)/(u+v+1.4))[..., None]
    cycle = (1.-weight)*a+weight*b
    seed = .30*first_blend.astype("<f4").astype(float)+.70*cycle
    seed[np.ix_(rows, cols)] = g.xyz
    gap = np.linalg.norm(a-b, axis=2)
    initial = np.linalg.norm(first-second, axis=2)
    risk = .5*(ra+rb.T)+.4*gap+.15*(qa+qb.T)+.16*initial
    return seed, prior, risk


def _parts(grid, shape):
    """Cover disjoint cores with five extra pitches for CT context."""
    h, w = grid.shape[:2]
    pending = [(0, h, 0, w)]
    while pending:
        a, b, c, d = pending.pop()
        if b-a <= 20 and d-c <= 20:
            y, x = max(a-5, 0), max(c-5, 0)
            region = np.s_[y:b+5, x:d+5]
            try:
                keys = _keys(grid[region], shape)
            except _Reject:
                if max(b-a, d-c) <= 4:
                    raise ValueError("Check lattice orientation and scan extent") from None
            else:
                yield (a, b, c, d), region, np.s_[a-y:b-y, c-x:d-x], keys
                continue
        if b-a > 20 or (d-c <= 20 and b-a >= d-c):
            mid = (a+b)//2
            pending.extend([(a, mid, c, d), (mid, b, c, d)])
        else:
            mid = (c+d)//2
            pending.extend([(a, b, c, mid), (a, b, mid, d)])


def _refine(scan, grid, pinned, windows):
    out = np.empty_like(grid, dtype=float)
    for (a, b, c, d), region, keep, keys in _parts(grid, np.asarray(scan.shape)):
        win = _window(scan, keys)
        local = grid[region].astype(float)-win.origin
        fitted = register(win.image, local, free=~pinned[region], passes=4)
        out[a:b, c:d] = fitted[keep]+win.origin
        windows.append(dict(phase="refine", rows=[a, b-1], cols=[c, d-1],
                            blocks=len(keys), ct_sha256=win.sha256))
        del win
    out[pinned] = grid[pinned]
    return out


def _support(scan, rounded, windows):
    """Probe the assembled coordinates, including cells crossing a seam."""
    support = np.zeros(rounded.shape[:2], dtype=bool)
    for (a, b, c, d), region, keep, keys in _parts(rounded, np.asarray(scan.shape)):
        win = _window(scan, keys)
        support[a:b, c:d] = _evidence(win.image, rounded[region]-win.origin)[keep]
        windows.append(dict(phase="verify", rows=[a, b-1], cols=[c, d-1],
                            blocks=len(keys), ct_sha256=win.sha256))
        del win
    return support


def _keep(grid, prior, support, pinned):
    """Require edge-connected faces touching at least one real landmark."""
    def normals(p):
        return np.cross(p[1:, 1:]-p[:-1, :-1], p[1:, :-1]-p[:-1, 1:])

    aligned = dot(normals(grid), normals(prior)) > 0.
    valid = support & ~_touch(~(aligned & consistent_faces(grid)))
    anchors = np.zeros((len(valid)-1, valid.shape[1]-1), bool)
    for i, j in np.ndindex(2, 2):
        anchors |= pinned[i:i+anchors.shape[0], j:j+anchors.shape[1]]
    while True:
        faces = quadrilaterals(valid)
        labels, n = ndi.label(faces)
        attached = np.zeros(n+1, bool)
        attached[labels[faces & anchors]] = True
        lost = faces & ~attached[labels]
        if not lost.any():
            return valid & _touch(faces)
        valid &= ~_touch(lost)


def lattice(scan, guides, *, inspect=None, max_risk=None):
    """Trace a lattice in uint8 ZYX CT. Return the final masked Span.

    inspect, when supplied, receives the unfiltered spline and the full
    trial positions. Use the returned mask for any exported geometry.
    Coordinates are rounded as in TIFXYZ before all final tests.
    """
    if not isinstance(guides, Lattice):
        raise TypeError("Expected a Lattice")
    if inspect is not None and not callable(inspect):
        raise TypeError("Expected a callable inspection hook")
    if max_risk is not None and (not np.isscalar(max_risk) or not np.isfinite(max_risk)
                                 or max_risk < 0.):
        raise ValueError("Expected a nonnegative finite risk threshold")
    if not isinstance(scan, PublicScan) and np.dtype(scan.dtype) != np.uint8:
        raise ValueError("Expected uint8 CT")
    shape = _check_shape(scan.shape)
    if np.any(guides.xyz > shape[::-1]-1):
        raise ValueError("Landmark lies outside the acquisition")
    rows, cols = guides.rows-guides.rows[0], guides.cols-guides.cols[0]
    pinned = np.zeros(guides.shape, bool)
    pinned[np.ix_(rows, cols)] = True
    windows = []
    seed, prior, risk = _cross(scan, guides, windows)
    grid = _refine(scan, seed, pinned, windows)
    rounded = grid.astype("<f4").astype(float)
    if not np.isfinite(rounded).all():
        raise ArithmeticError("Non-finite CT estimate")
    risk = risk+.5*np.linalg.norm(rounded-seed, axis=2)
    if not np.isfinite(risk).all():
        raise ArithmeticError("Non-finite CT inspection score")
    support = _support(scan, rounded, windows)
    support &= ((rounded >= 0.) & (rounded <= shape[::-1]-1)).all(axis=2)
    if max_risk is not None:
        support &= risk <= max_risk
    valid = _keep(rounded, prior, support, pinned)
    if inspect is not None:
        inspect(prior.copy(), rounded.copy())
    return Span(np.where(valid[..., None], rounded, -1.), valid, risk, guides.digest(), tuple(windows))


def extract_lattice(path, rows, cols):
    """Detach a sparse lattice from an existing pitch-20 TIFXYZ."""
    from .tifxyz import read_tifxyz
    rows = _index(rows, "rows", 192, (3, 12))
    cols = _index(cols, "cols", 192, (3, 12))
    xyz, valid, info = read_tifxyz(path)
    if not np.allclose(info["scale"], (.05, .05), rtol=0., atol=1.e-8):
        raise ValueError("A pitch-20 TIFXYZ is required")
    if rows[-1] >= len(xyz) or cols[-1] >= xyz.shape[1]:
        raise ValueError("Lattice lies outside the mesh")
    sites = np.ix_(rows, cols)
    if not valid[sites].all():
        raise ValueError("A lattice landmark is missing")
    return Lattice(rows, cols, xyz[sites])
