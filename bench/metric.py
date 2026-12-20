"""Seven-point extension scores in native XYZ voxels.

Independent NumPy/SciPy implementation of the protocol published by CanadaApollo6
for ScrollPrize/villa PR 3024. Reference specification and evaluation records:
https://huggingface.co/CanadaApollo6/sheet-tracer-ct-accept/tree/36262f70820155b196e5c2cd3468923011e34201/eval
Face validity follows the PR's ct_accept/consensus.py at d4f8ee852f85.

Feed raw ATLAS grids to score() or Reference(). The heading in the manifest
is applied once here. Predictions start at row zero and advance in row order.
The benchmark uses two different denominators. Forward coverage measures all
reference queries, including when tracing stops. Reverse counts measure only
the predicted faces in the nominal scoring band.

Folded faces count toward the published metrics and are flagged as "bad".
In particular, opposite corners at identical XYZ can map two local normals
to the very same closest point. Scores for those degenerate faces can depend
on floating-point tie breaking, even if the distances themselves agree.
"""

from itertools import combinations
from operator import index

import numpy as np
from scipy.spatial import cKDTree


_ACROSS = np.arange(40, 321, 8)
_DEPTH = np.arange(24, 201, 8)
_RADIUS = 8.0


def orient(grid, heading):
    """View an unrotated ATLAS grid as (advance, lateral, XYZ)."""
    data = np.asarray(grid)
    if data.ndim != 3 or data.shape[2] != 3 or min(data.shape[:2]) < 2:
        raise ValueError("Expected an H x W x 3 reference grid with H,W >= 2")
    if index(heading) not in range(4):
        raise ValueError("heading must be an integer in [0, 3]")
    return np.rot90(data, heading).swapaxes(0, 1)


def _dot(x, y):
    return np.einsum("...i,...i->...", x, y)


def _ratio(x, y):
    return np.divide(x, y, out=np.zeros_like(x), where=y != 0)


def _valid_faces(grid, pitch, mask=None):
    valid = np.isfinite(grid).all(-1) & (grid.min(-1) >= 0) & (grid.max(-1) > 0)
    if mask is not None:
        valid &= mask
    valid = valid[:-1, :-1] & valid[:-1, 1:] & valid[1:, :-1] & valid[1:, 1:]
    # Test the diagonals too. A short set of edges alone can span a torn sheet.
    corners = (grid[:-1, :-1], grid[:-1, 1:], grid[1:, :-1], grid[1:, 1:])
    with np.errstate(invalid="ignore", over="ignore"):
        for a, b in combinations(corners, 2):
            valid &= np.linalg.norm(a - b, axis=-1) < 2.7 * pitch
    return valid


def _faces(grid, rows, cols):
    """Return one 00,10,01,11 bilinear patch per (row, column) pair."""
    at = grid[rows[:, None] + [0, 0, 1, 1], cols[:, None] + [0, 1, 0, 1]]
    return at.astype(np.float64, copy=False)


def _frame(faces):
    origin, right, down, end = faces.transpose(1, 0, 2)
    return origin, right - origin, down - origin, (end - down) - (right - origin)


def _normal(faces, u, v):
    _, x, y, twist = _frame(faces)
    n = np.cross(y + np.asarray(u)[..., None] * twist,
                 x + np.asarray(v)[..., None] * twist)
    return _ratio(n, np.linalg.norm(n, axis=1, keepdims=True))


def _roots(p):
    """Real stationary parameters in (0,1), by batched companion matrices."""
    out = np.full((len(p), 5), np.nan)
    # A nearly affine face may have tiny trailing terms. On [0,1] their
    # effect is below roundoff, while dividing by them ill-conditions roots.
    floor = np.max(abs(p), axis=1, keepdims=True) * np.finfo(float).eps
    degree = (np.arange(6) * (abs(p) > floor)).max(axis=1)
    for k in range(1, 6):
        ids = np.flatnonzero(degree == k)
        if not len(ids):
            continue
        last = -p[ids, :k] / p[ids, k, None]
        if k == 1:
            roots = last
        else:
            matrix = np.tile(np.eye(k, k=1), (len(ids), 1, 1))
            matrix[:, -1] = last
            z = np.linalg.eigvals(matrix)
            roots = np.where(abs(z.imag) < 1e-7, z.real, np.nan)
        out[ids, :k] = np.where((roots > 0) & (roots < 1), roots, np.nan)
    return out


def _nearest(points, faces):
    """Minimize squared distance for each independent (point, patch) pair.

    At fixed u the patch is a line segment Y(u) + v Z(u), relative to
    the query. The unconstrained distance squared is ||Y x Z||² / ||Z||².
    Its derivative gives a quintic. Check every interior solution and
    explicitly project onto all four edges, including collapsed edges.
    """
    a, b, c, d = _frame(faces)
    a = a - points
    distances = np.full((len(faces), 9), np.inf)
    us = np.zeros_like(distances)
    vs = np.zeros_like(distances)
    for slot, (origin, edge) in enumerate(((a, b), (a + c, b + d),
                                           (a, c), (a + b, c + d))):
        t = np.clip(_ratio(-_dot(origin, edge), _dot(edge, edge)), 0, 1)
        residual = origin + edge * t[:, None]
        distances[:, slot] = _dot(residual, residual)
        us[:, slot], vs[:, slot] = (t, slot) if slot < 2 else (slot - 2, t)

    f = np.cross(a, c)
    g = np.cross(b, c) + np.cross(a, d)
    h = np.cross(b, d)
    # N = ||f + u g + u² h||² and D = ||c + u d||².
    n0, n1, n2 = _dot(f, f), 2 * _dot(f, g), _dot(g, g) + 2 * _dot(f, h)
    n3, n4 = 2 * _dot(g, h), _dot(h, h)
    d0, d1, d2 = _dot(c, c), 2 * _dot(c, d), _dot(d, d)
    roots = _roots(np.column_stack((
        n1*d0 - n0*d1, 2*(n2*d0 - n0*d2), 3*n3*d0 + n2*d1 - n1*d2,
        4*n4*d0 + 2*n3*d1, 3*n4*d1 + n3*d2, 2*n4*d2,
    )))
    pair, which = np.nonzero(np.isfinite(roots))
    u = roots[pair, which]
    y = a[pair] + u[:, None] * b[pair]
    z = c[pair] + u[:, None] * d[pair]
    v = _ratio(-_dot(y, z), _dot(z, z))
    residual = y + v[:, None] * z
    ds = np.where((v > 0) & (v < 1), _dot(residual, residual), np.inf)
    ids = pair, which + 4
    distances[ids], us[ids], vs[ids] = ds, u, v
    best = np.arange(len(points)), distances.argmin(axis=1)
    return distances[best], us[best], vs[best]


class _Surface:
    """Index patch centres. Bounding spheres and boxes give safe pruning."""

    def __init__(self, faces):
        self.faces = faces
        centers = faces.mean(axis=1)
        self.tree = cKDTree(centers)
        self.size = np.linalg.norm(faces - centers[:, None], axis=2).max(axis=1)
        self.lo, self.hi = faces.min(axis=1), faces.max(axis=1)

    def measure(self, points, normals):
        distances = np.full(len(points), np.inf)
        cosine = np.zeros(len(points))
        if not len(points) or not len(self.faces):
            return distances, cosine
        # A patch centre lies on its surface, so it bounds the solution.
        upper = np.minimum(self.tree.query(points)[0], _RADIUS) + 1e-7
        groups = self.tree.query_ball_point(points, upper + self.size.max())
        counts = np.fromiter(map(len, groups), dtype=np.intp)
        if not counts.any():
            return distances, cosine
        i = np.repeat(np.arange(len(points)), counts)
        j = np.concatenate(groups).astype(np.intp, copy=False)
        gap = np.maximum(0, np.maximum(self.lo[j] - points[i], points[i] - self.hi[j]))
        use = _dot(gap, gap) <= upper[i] ** 2
        i, j = i[use], j[use]
        if not len(i):
            return distances, cosine

        ds, u, v = _nearest(points[i], self.faces[j])
        # Equal distances go to the first face in row-major order.
        order = np.lexsort((j, ds, i))
        win = order[np.r_[True, np.diff(i[order]) != 0]]
        win = win[ds[win] <= _RADIUS ** 2 + 1e-9]
        ids = i[win]
        distances[ids] = np.sqrt(ds[win])
        target = _normal(self.faces[j[win]], u[win], v[win])
        cosine[ids] = _dot(target, normals[ids])
        return distances, cosine


def _band(g, valid, site):
    """Sample constant fractional columns at fixed distances from the seed."""
    row, lo, hi = (index(site[key]) for key in ("row", "lo", "hi"))
    if not (0 <= row < len(g)-1 and 0 <= lo < hi-1 < g.shape[1]):
        raise ValueError("Invalid ATLAS starter bounds")
    seed = g[row, lo:hi].astype(float)
    arc = np.r_[0., np.linalg.norm(np.diff(seed, axis=0), axis=1).cumsum()]
    if not np.isfinite(arc).all() or arc[-1] < _ACROSS[-1]:
        raise ValueError("Reference seed does not span the lateral queries")
    along = np.interp(_ACROSS, arc, np.arange(lo, hi))
    column = np.floor(along).astype(np.intp)
    u = along - column
    if column.max() >= g.shape[1]-1:
        raise ValueError("Reference seed ends outside the valid columns")
    lines = (1-u[:, None]) * g[row:, column] + u[:, None] * g[row:, column+1]
    lengths = np.linalg.norm(np.diff(lines, axis=0), axis=-1)
    arc = np.vstack([np.zeros(len(column)), lengths.cumsum(axis=0)])
    end = (arc[None] >= _DEPTH[:, None, None]).argmax(axis=1)
    if not end.all():
        raise ValueError("Reference does not reach the full scoring depth")
    lane = np.arange(len(column))
    v = (_DEPTH[:, None] - arc[end-1, lane]) / lengths[end-1, lane]
    r = (row + end - 1).ravel()
    c = np.broadcast_to(column, end.shape).ravel()
    if not valid[r, c].all():
        raise ValueError("Missing or torn face in reference band")
    patches = _faces(g, r, c)
    u, v = np.broadcast_to(u, end.shape).ravel(), v.ravel()
    a, dx, dy, twist = _frame(patches)
    xyz = a + u[:, None]*dx + v[:, None]*dy + (u*v)[:, None]*twist
    return xyz, _normal(patches, u, v)


class Reference:
    """Prepare a single ATLAS start once, then score any number of methods."""

    def __init__(self, grid, site):
        g = orient(grid, site["heading"])
        valid = _valid_faces(g, 2)
        self.points, self.normals = _band(g, valid, site)
        self.surface = _Surface(_faces(g, *np.nonzero(valid)))

    def score(self, xyz, ok, *, diagnostics=False):
        """Score a predicted grid, optionally returning (metrics, arrays).

        In arrays, distance and cosine are [depth, across]. Reverse values
        are vectors indexed by face_rc (row and column of the top-left
        predicted corner). Distances outside the search radius are infinite.
        bad_face_rc identifies all non-positive corner Jacobians by face,
        including faces outside the reverse scoring band.
        """
        xyz, ok = np.asarray(xyz), np.asarray(ok)
        if (ok.ndim != 2 or ok.dtype != np.bool_ or xyz.shape != (*ok.shape, 3)
                or not len(xyz) or ok.shape[1] < 2):
            raise ValueError("Expected R x C x 3 XYZ and a matching Boolean mask")
        if not np.isfinite(xyz[ok]).all() or (xyz[ok] < 0).any():
            raise ValueError("Invalid XYZ marked as present")
        valid = _valid_faces(xyz, 20, ok)
        rows, cols = np.nonzero(valid)
        faces = _faces(xyz, rows, cols)
        pred = _Surface(faces)
        distance, cosine = pred.measure(self.points, self.normals)
        distance = distance.reshape(len(_DEPTH), len(_ACROSS))
        cosine = cosine.reshape(distance.shape)
        hit = (distance <= 4) & (cosine >= .8)
        mid = _DEPTH >= 80

        depth = (rows + .5) * 20
        across = (cols + .5) * 360 / valid.shape[1]
        keep = (depth >= 80) & (depth <= 200) & (across >= 40) & (across <= 320)
        center_normal = _normal(faces, .5, .5)
        rd, rc = self.surface.measure(pred.tree.data[keep], center_normal[keep])
        _, x, y, twist = _frame(faces)
        folded = np.zeros(len(faces), dtype=bool)
        for du in (x, x + twist):
            for dv in (y, y + twist):
                folded |= _dot(np.cross(dv, du), center_normal) <= 0

        result = {
            "coverage": float(hit[mid].mean()),
            "within": float((distance[mid] <= 4).mean()),
            "early": float(hit[~mid].mean()),
            "late": float(hit[_DEPTH >= 160].mean()),
            "missed": float((distance[mid] >= 8).mean()),
            "reverse": int(np.count_nonzero((rd <= 4) & (rc >= .8))),
            "off": int(np.count_nonzero(rd >= 8)),
            "predicted": len(rd),
            "bad": int(folded.sum()),
            "quads": len(faces),
            "steps": len(xyz) - 1,
        }
        if not diagnostics:
            return result
        return result, {
            "depth": _DEPTH.copy(), "across": _ACROSS.copy(),
            "distance": distance, "cosine": cosine,
            "reference_xyz": self.points.reshape(*distance.shape, 3).copy(),
            "reverse_distance": rd, "reverse_cosine": rc,
            "face_rc": np.column_stack((rows[keep], cols[keep])),
            "bad_face_rc": np.column_stack((rows[folded], cols[folded])),
        }


def score(grid, site, xyz, ok, *, diagnostics=False):
    """Score one extension against an unoriented pitch-2 ATLAS XYZ grid."""
    return Reference(grid, site).score(xyz, ok, diagnostics=diagnostics)
