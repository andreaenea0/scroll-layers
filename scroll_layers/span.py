"""Fit editable TIFXYZ geometry between sparse curves on the same papyrus sheet."""

from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi
from scipy.interpolate import CubicSpline

from ._bridge import bridge
from ._geometry import consistent_faces, dot, normal, quadrilaterals
from .tifxyz import read_tifxyz, write_tifxyz
from .volume import PublicScan, _assemble, _check_shape


def _index(values, name, maximum, gap):
    index = np.asarray(values)
    if (index.ndim != 1 or index.dtype.kind not in "iu" or len(index) < 2
            or np.any(index < 0) or np.any(index > 2**30)):
        raise ValueError(f"{name} must be a sequence of nonnegative integer grid indices")
    index = index.astype(np.int64)
    size = index[-1]-index[0]
    step = np.diff(index)
    if size > maximum or (step < gap[0]).any() or (step > gap[1]).any():
        raise ValueError(f"{name} must increase in steps of {gap[0]} to {gap[1]} over at most {maximum} cells")
    return index


@dataclass(frozen=True)
class Guides:
    """Matching landmarks at pitch-20 grid indices. Use absolute native XYZ.

    The output starts at rows[0], cols[0]. A row step of 12 represents
    a nominal gap of 240 voxels. Cross-curve correspondences are required.
    """
    rows: np.ndarray
    cols: np.ndarray
    xyz: np.ndarray

    def __post_init__(self):
        rows = _index(self.rows, "rows", 1024, (2, 16))
        cols = _index(self.cols, "cols", 2048, (1, 3))
        if cols[-1]-cols[0] < 6:
            raise ValueError("Provide at least 120 voxels of width")
        p = np.asarray(self.xyz)
        if p.shape != (len(rows), len(cols), 3) or p.dtype.kind not in "iuf":
            raise ValueError("Expected len(rows) × len(cols) × 3 XYZ coordinates")
        p = p.astype(np.float64)
        if not np.isfinite(p).all() or p.min() < 0 or p.max() > 2**30:
            raise ValueError("Provide valid finite coordinates in native XYZ")
        # Distinct grid sites must remain distinguishable in a float32 TIFXYZ.
        sites = p.astype("<f4").reshape(-1, 3)
        if len(np.unique(sites, axis=0)) != len(sites):
            raise ValueError("Repeated guide position. Check for doubled-back or overlapping curves.")
        for axis, step in enumerate((np.diff(rows)[:, None], np.diff(cols)[None, :])):
            span = np.linalg.norm(np.diff(p, axis=axis), axis=-1)
            if (span < 4.*step).any() or (span > 34.*step).any():
                raise ValueError("Inconsistent spacing or correspondence between guide samples")
        for key, value in (("rows", rows), ("cols", cols), ("xyz", p)):
            value.setflags(write=False)
            object.__setattr__(self, key, value)

    @property
    def shape(self):
        return tuple(int(a[-1]-a[0]+1) for a in (self.rows, self.cols))

    @classmethod
    def read(cls, path):
        """Read a guide JSON file without opening a reference surface."""
        g = json.loads(Path(path).read_bytes())
        return cls(g["rows"], g["cols"], g["xyz"])

    def record(self):
        return dict(rows=self.rows.tolist(), cols=self.cols.tolist(), xyz=self.xyz.tolist())

    def digest(self):
        raw = json.dumps(self.record(), sort_keys=True, separators=(",", ":"), allow_nan=False)
        return hashlib.sha256(raw.encode()).hexdigest()


def extract_guides(path, rows, cols):
    """Detach only the selected vertices from a pitch-20 input TIFXYZ."""
    rows = _index(rows, "rows", 1024, (2, 16))
    cols = _index(cols, "cols", 2048, (1, 3))
    grid, valid, metadata = read_tifxyz(path)
    if not np.allclose(metadata["scale"], (.05, .05), rtol=0., atol=1e-8):
        raise ValueError("A TIFXYZ with nominal pitch 20 is required")
    if rows[-1] >= len(grid) or cols[-1] >= grid.shape[1]:
        raise ValueError("Guide indices outside the mesh")
    indices = np.ix_(rows, cols)
    if not valid[indices].all():
        raise ValueError("A requested guide sample is missing")
    return Guides(rows, cols, grid[indices])


@dataclass(frozen=True)
class Span:
    """Native pitch-20 surface, diagnostic scores and CT fingerprints."""
    xyz: np.ndarray
    valid: np.ndarray
    risk: np.ndarray
    anchors_sha256: str
    windows: tuple

    @property
    def faces(self):
        return quadrilaterals(self.valid)

    def save(self, directory, *, voxel_um=None, metadata=None):
        if not self.faces.any():
            raise ValueError("No complete CT-supported faces survived")
        record = {"method": "scroll-layers-span", "guides_sha256": self.anchors_sha256,
                  "windows": self.windows}
        return write_tifxyz(directory, self.xyz, self.valid, pitch=(20., 20.),
                            metadata=dict(metadata or {}, span=record), voxel_um=voxel_um)


def _bands(guides):
    """Cubic guide for each gap. Evaluate only the required part of the lattice."""
    rows = guides.rows-guides.rows[0]
    cols = guides.cols-guides.cols[0]
    x = np.linspace(0, cols[-1], int(cols[-1])*5+1)
    # Interpolate rows on the sparse columns first for long documents.
    # On a single band the two natural spline operators commute.
    curve = CubicSpline(rows, guides.xyz, axis=0, bc_type="natural")
    for a, b in zip(rows, rows[1:]):
        y = np.linspace(a, b, int(b-a)*5+1)
        band = CubicSpline(cols, curve(y), axis=1, bc_type="natural")(x)
        yield int(a), int(b), band


def _keys(guide, shape):
    """Visit a tube extending 85 voxels along both guide normals."""
    v = guide[::3, ::3]
    n = normal(guide, 1.3)[::3, ::3]
    offsets = np.linspace(-85., 85., 16)
    points = (v[:, :, None]+offsets[:, None]*n[:, :, None]).reshape(-1, 3)
    margin = np.array([[x, y, z] for x in (-9., 9.) for y in (-9., 9.) for z in (-9., 9.)])
    blocks = ((points[:, None]+margin)[..., ::-1]//128).astype(np.int32).reshape(-1, 3)
    blocks = np.unique(blocks, axis=0)
    blocks = blocks[((blocks >= 0) & (128*blocks < shape)).all(axis=1)]
    if not len(blocks):
        raise ValueError("Interpolated band lies outside the scan")
    return tuple(map(tuple, blocks.tolist()))


def _window(scan, keys):
    if isinstance(scan, PublicScan):
        if scan.fetch and scan.workers > 1:
            with ThreadPoolExecutor(scan.workers) as pool:
                list(pool.map(scan._ensure, keys))
        else:
            for key in keys:
                scan._ensure(key)
        return _assemble(scan.shape, keys, scan._read)
    return _assemble(scan.shape, keys, lambda key, slices: scan[slices])


def _tiles(band, shape):
    """Extract cores with up to 12 cells of overlap on each side.

    Return both endpoints of a tile. Adjacent tiles share the same seam
    vertex, which is merged in the caller before testing the final faces.
    """
    last = (band.shape[1]-1)//5
    todo = [(0, last)]
    while todo:
        a, b = todo.pop()
        left, right = max(0, a-12), min(last, b+12)
        part = band[:, 5*left:5*right+1]
        if right-left <= 300:
            keys = _keys(part, shape)
            size = np.prod(np.ptp(np.asarray(keys), axis=0)+1, dtype=object)*128**3
            if size <= 2**31:
                yield a, b, left, part, keys
                continue
        if b-a <= 6:
            raise ValueError("Band does not fit a 2 GiB CT window. Use closer guides.")
        mid = (a+b)//2
        todo.extend(((mid, b), (a, mid)))


def _touch(mask):
    touch = np.zeros((mask.shape[0]+1, mask.shape[1]+1), bool)
    for i, j in np.ndindex(2, 2):
        touch[i:i+mask.shape[0], j:j+mask.shape[1]] |= mask
    return touch


def _attach(grid, prior, support, rows):
    """Remove degenerate, flipped or isolated faces from the full joined grid."""
    def face_normals(p):
        return np.cross(p[1:, 1:]-p[:-1, :-1], p[1:, :-1]-p[:-1, 1:])

    aligned = dot(face_normals(grid), face_normals(prior)) > 0.
    valid = support & ~_touch(~(aligned & consistent_faces(grid)))
    face = quadrilaterals(valid)
    labels, count = ndi.label(face)
    keep = np.zeros(count+1, bool)
    for row in rows:
        keep[labels[max(0, row-1):row+1]] = True
    keep[0] = False
    return _touch(keep[labels]) & valid


def span(scan, guides, *, inspect=None, max_risk=None, fit="full"):
    """Trace gaps from public CT, a local Zarr array or a uint8 ZYX array.

    The default full fit uses the whole profile correction. Auto weights
    each fit by CT texture and walk separation. Register adds a symmetric
    profile match to auto. None uses the fused walks.
    The optional callback inspect(a,b,stages) receives one copy per gap.
    The inclusive indices a and b are relative to the output, in increasing
    row order. The intermediate grids are unmasked diagnostic estimates.
    The returned Span always applies CT, topology and connectivity checks.
    """
    if fit not in ("full", "auto", "register", "none"):
        raise ValueError("Choose fit from full, auto, register and none")
    if not isinstance(guides, Guides):
        raise TypeError("Expected Guides")
    if inspect is not None and not callable(inspect):
        raise TypeError("Expected a callable for intermediate grids")
    if max_risk is not None and (not np.isscalar(max_risk) or not np.isfinite(max_risk)
                                 or max_risk < 0):
        raise ValueError("max_risk must be finite and nonnegative")
    if not isinstance(scan, PublicScan) and np.dtype(scan.dtype) != np.uint8:
        raise ValueError("Native uint8 intensity expected")
    shape = _check_shape(scan.shape)
    if np.any(guides.xyz > shape[::-1]-1):
        raise ValueError("Guide point outside scan")
    size = guides.shape
    result = np.zeros((*size, 3), dtype=float)
    prior = np.zeros_like(result)
    support = np.ones(size, bool)
    risk = np.zeros(size)
    windows = []
    for a, b, band in _bands(guides):
        width = size[1]
        height = b-a+1
        visits = np.zeros((1, width), dtype=np.int32)
        joined = {}
        for i, j, left, part, keys in _tiles(band, shape):
            win = _window(scan, keys)
            stages, has_ct, score, weight = bridge(win.image, part-win.origin, fit=fit)
            region = np.s_[a:b+1, i:j+1]
            inside = np.s_[:, i-left:j-left+1]
            support[region] &= has_ct[inside]
            risk[region] = np.maximum(risk[region], score[inside])
            for name, grid in stages.items():
                if inspect is None and name not in ("solution", "spline"):
                    continue
                if name not in joined:
                    joined[name] = np.zeros((height, width, 3))
                joined[name][:, i:j+1] += grid[inside]+win.origin
            visits[:, i:j+1] += 1
            windows.append(dict(rows=[a, b], cols=[i, j], blocks=len(keys), ct_sha256=win.sha256,
                                fit=fit, fit_weight=weight))
            del win, stages
        if not visits.all():
            raise ArithmeticError("Tiling left a gap")
        for grid in joined.values():
            grid /= visits[..., None]
        if inspect is not None:
            inspect(a, b, {k: v.copy() for k, v in joined.items()})
        result[a:b+1] = joined["solution"]
        prior[a:b+1] = joined["spline"]

    rr, cc = guides.rows-guides.rows[0], guides.cols-guides.cols[0]
    result[np.ix_(rr, cc)] = guides.xyz
    support &= ((result >= 0.) & (result <= shape[::-1]-1)).all(axis=2)
    if max_risk is not None:
        support &= risk <= max_risk
    valid = _attach(result.astype(np.float32), prior, support, rr)
    return Span(np.where(valid[..., None], result, -1.), valid, risk, guides.digest(), tuple(windows))
