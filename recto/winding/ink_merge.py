# SPDX-License-Identifier: MIT
"""Merge one family of overlapping Ink Box sheets on a pitch-two ZYX chart.

The inputs use local ZYX vectors. Camera.base + sheet is native global ZYX.
Each output vertex belongs to exactly one original sheet. The only depth
interpolation is inside an observed source triangle. No ink values are used
to build the mesh, choose a wrap or assign seams.

The orthographic output can describe a single-valued patch. A true return
needs another chart. Keep the diagnostics with any evaluation.
"""
from dataclasses import dataclass
import numpy as np
from scipy import ndimage as ndi
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import maximum_flow, breadth_first_order


@dataclass
class Camera:
    base: np.ndarray
    center: np.ndarray
    ax: np.ndarray
    shift: np.ndarray


@dataclass
class Merged:
    grid: np.ndarray  # global native ZYX, float32, NaN outside
    valid: np.ndarray  # shape (2H-1, 2W-1), authoritative support
    prob: np.ndarray  # float32, zero outside valid
    owner: np.ndarray  # source index at pitch two, -1 outside
    camera: Camera  # base zero, coordinates already global
    diagnostics: dict

    def export(self, directory, volume_id=None):
        """Write one TIFXYZ directory. Requires the existing tifffile package."""
        import json
        from pathlib import Path
        import uuid
        import tifffile

        dest = Path(directory)
        ok = np.isfinite(self.grid).all(-1)
        if not _quads(ok).any():
            raise ValueError("No complete output quad")
        pts = self.grid[ok, ::-1]
        meta = dict(
            format="tifxyz",
            type="seg",
            scale=[0.5, 0.5],
            uuid=str(uuid.uuid4()),
            bbox=[pts.min(0).tolist(), pts.max(0).tolist()],
        )
        if volume_id:
            meta["volume"] = str(volume_id)
        dest.mkdir(exist_ok=False, parents=True)
        for i, xyz in enumerate("zyx"):
            t = np.where(ok, self.grid[..., i], -1).astype("<f4")
            tifffile.imwrite(dest / (xyz + ".tif"), t, metadata=None)
        (dest / "meta.json").write_text(json.dumps(meta, indent=2, allow_nan=False) + "\n")
        return meta


@dataclass
class _Patch:
    k: int
    camera: Camera
    grid: np.ndarray
    valid: np.ndarray
    prob: np.ndarray
    cells: np.ndarray
    rect: tuple = ()
    z: np.ndarray = None
    quality: np.ndarray = None


def _quads(a):
    return a[:-1, :-1] & a[1:, :-1] & a[:-1, 1:] & a[1:, 1:]


def _sl(rect):
    y0, x0, y1, x1 = rect
    return np.s_[y0:y1, x0:x1]


def _offset(rect, patch):
    y0, x0, y1, x1 = rect
    i, j = patch.rect[:2]
    return np.s_[y0 - i : y1 - i, x0 - j : x1 - j]


def _patch(k, item, max_edge):
    obj, grid, valid, prob = item
    obj = getattr(obj, "obj", obj)

    def value(key):
        return np.asarray(obj[key] if isinstance(obj, dict) else getattr(obj, key), dtype=float)

    c = Camera(*(value(key) for key in ("base", "center", "ax", "shift")))
    if (
        c.base.shape != (3,)
        or c.center.shape != (3,)
        or c.ax.shape != (3, 3)
        or c.shift.shape != (2,)
        or not np.isfinite(c.base + c.center).all()
        or not np.allclose(c.ax @ c.ax.T, np.eye(3), atol=1e-6)
    ):
        raise ValueError(f"Bad camera {k}")
    grid, valid, prob = map(np.asarray, (grid, valid, prob))
    if (
        grid.ndim != 3
        or grid.shape[2] != 3
        or min(grid.shape[:2]) < 2
        or not np.array_equal(np.array(grid.shape[:2]) - 1, c.shift)
        or not np.array_equal(valid.shape, 2 * c.shift + 1)
        or valid.shape != prob.shape
        or grid.dtype.kind != "f"
        or valid.dtype != np.bool_
        or prob.dtype.kind != "f"
    ):
        raise ValueError(f"Check sheet, mask or score shape and dtype at index {k}")
    # Input sheets are reliefs over exact tangent grids. This condition makes
    # camera inversion unambiguous when sampling the reader back onto a mesh.
    ok = np.isfinite(grid).all(-1)
    iy, ix = np.where(ok)
    for start in range(0, len(iy), 16000):
        sl = slice(start, start + 16000)
        uv = (grid[iy[sl], ix[sl]] - c.center) @ c.ax[:2].T + c.shift
        if np.max(abs(uv - 2 * np.column_stack((iy[sl], ix[sl])))) > 0.015:
            raise ValueError(f"Camera and local sheet disagree at index {k}")
    cells = _quads(ok)
    for axis in (0, 1):
        diff = np.diff(grid, axis=axis)
        bad = np.einsum("...k,...k->...", diff, diff) > max_edge**2
        if axis:
            cells &= ~(bad[1:] | bad[:-1])
        else:
            cells &= ~(bad[:, 1:] | bad[:, :-1])
    return _Patch(k, c, grid, valid, prob, cells)


def _frame(patches, max_pixels):
    """Choose one signed projection independent of chart order and handedness."""
    axes = []
    for p in patches:
        if not p.cells.any():
            continue
        i, j = np.where(p.cells)
        take = slice(None, None, max(1, len(i) // 2048))
        i, j = i[take], j[take]
        a = p.grid[i, j]
        b, d = p.grid[i + 1, j] - a, p.grid[i, j + 1] - a
        n = np.cross(b, d).astype(float)
        n /= np.maximum(1.0e-9, np.linalg.norm(n, axis=1, keepdims=True))
        axes.append(n)
    if not axes:
        raise ValueError("No complete input cells")
    normals = np.vstack(axes)
    axis = np.linalg.eigh(normals.T @ normals)[1][:, -1]
    if axis[np.argmax(abs(axis))] < 0:
        axis = -axis
    up = [1.0, 0.0, 0.0] if abs(axis[0]) < 0.95 else [0.0, 1.0, 0.0]
    col = np.cross(axis, up)
    col /= np.linalg.norm(col)
    ax = np.stack([np.cross(col, axis), col, axis])

    # Work in local doubles until the final native float32 export.
    center = np.mean([p.camera.base + p.camera.center for p in patches], axis=0)
    lo, hi = np.full(2, np.inf), np.full(2, -np.inf)
    for p in patches:
        if not p.cells.any():
            continue
        pts = p.grid[_vertices(p.cells)] + (p.camera.base - center)
        uv = (pts @ ax[:2].T) * 0.5
        lo = np.minimum(lo, uv.min(0))
        hi = np.maximum(hi, uv.max(0))
    lo, hi = np.floor(lo + 0.00001), np.ceil(hi - 0.00001)
    shape = tuple((hi - lo + 1).astype(int))
    if min(shape) < 2 or int(shape[0]) * int(shape[1]) > max_pixels:
        raise ValueError(f"Unsafe output size {shape}. Check the component and acquisition.")
    return Camera(np.zeros(3), center + (lo + hi) @ ax[:2], ax, hi - lo)


def _vertices(quads):
    a = np.zeros((quads.shape[0] + 1, quads.shape[1] + 1), bool)
    for i, j in ((0, 0), (0, 1), (1, 0), (1, 1)):
        a[i : i + quads.shape[0], j : j + quads.shape[1]] |= quads
    return a


def _det(a, b):
    return a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]


def _raster(p, frame):
    """Exact orthographic z-buffer with a fold test, projected only on observed quads."""
    shape = (frame.shift + 1).astype(int)
    if not p.cells.any():
        return dict(vertices=0, reversed=0, duplicate_rays=0)
    xyz = p.grid + (p.camera.base - frame.center)
    proj = xyz @ frame.ax.T
    del xyz
    proj[..., :2] = 0.5 * (proj[..., :2] + frame.shift)
    v = proj[_vertices(p.cells), :2]
    lo = np.maximum(np.floor(v.min(0)).astype(int), 0)
    hi = np.minimum(np.ceil(v.max(0)).astype(int) + 1, shape)
    del v
    p.rect = tuple(map(int, (*lo, *hi)))
    proj[..., :2] -= lo
    small = np.full(hi - lo, np.inf, "f4")
    large = np.full(hi - lo, -np.inf, "f4")
    reverse = np.zeros(hi - lo, bool)
    sign = np.sign(np.cross(*p.camera.ax[:2]) @ frame.ax[2])
    if sign == 0:
        sign = 1.0
    iy, ix = np.where(p.cells)
    reversed_count = 0

    def raster(a, b, d):
        u, v = b - a, d - a
        det = _det(u, v)
        back = det * sign < 0.08
        inv = np.divide(1.0, det, out=np.zeros_like(det), where=abs(det) > 1e-8)
        mn = np.ceil(np.minimum(np.minimum(a[:, :2], b[:, :2]), d[:, :2]) - 1e-5).astype(int)
        mx = np.floor(np.maximum(np.maximum(a[:, :2], b[:, :2]), d[:, :2]) + 1e-5).astype(int)
        mn = np.maximum(mn, 0)
        mx = np.minimum(mx, np.asarray(small.shape) - 1)
        steps = (mx - mn).max(0) + 1
        for r in range(steps[0]):
            for c in range(steps[1]):
                i, j = mn[:, 0] + r, mn[:, 1] + c
                y, x = i - a[:, 0], j - a[:, 1]
                l = (y * v[:, 1] - x * v[:, 0]) * inv
                m = (x * u[:, 0] - y * u[:, 1]) * inv
                keep = (
                    (i <= mx[:, 0])
                    & (j <= mx[:, 1])
                    & (inv != 0.0)
                    & (l >= -1.0e-5)
                    & (m >= -1.0e-5)
                    & (l + m <= 1.0 + 1.0e-5)
                )
                if not keep.any():
                    continue
                loc = i[keep], j[keep]
                z = (a[keep, 2] + l[keep] * u[keep, 2] + m[keep] * v[keep, 2]).astype("f4")
                np.minimum.at(small, loc, z)
                np.maximum.at(large, loc, z)
                np.logical_or.at(reverse, loc, back[keep])
        return back

    for start in range(0, len(iy), 12000):
        sl = slice(start, start + 12000)
        i, j = iy[sl], ix[sl]
        a, b = proj[i, j], proj[i + 1, j]
        d, e = proj[i + 1, j + 1], proj[i, j + 1]
        folded = raster(a, b, d) | raster(a, d, e)
        p.cells[i[folded], j[folded]] = False
        reversed_count += int(folded.sum())
    duplicate = (large - small) > 0.05
    valid = np.isfinite(small) & ~duplicate & ~reverse
    valid &= _vertices(_quads(valid))
    small[~valid] = np.nan
    p.z = small
    # Reader confidence never votes for which physical wrap is retained.
    distance = ndi.distance_transform_edt(np.pad(valid, 1))[1:-1, 1:-1]
    p.quality = (distance / 32).astype("f4")
    return dict(vertices=int(valid.sum()), reversed=reversed_count, duplicate_rays=int(duplicate.sum()))


def _overlap(a, b):
    y0, x0, y1, x1 = a.rect
    r0, c0, r1, c1 = b.rect
    rect = max(y0, r0), max(x0, c0), min(y1, r1), min(x1, c1)
    if rect[0] >= rect[2] or rect[1] >= rect[3]:
        return None
    return _offset(rect, a), _offset(rect, b)


def _quarantine(patches, order, match, source):
    """Stop a migrating proposal from exporting its unsupported far side.

    Where two depth modes clearly disagree, prefer the larger local vote
    and then the chart better connected to its neighbors. An extension
    must remain reachable from an agreeing overlap on the same proposal
    without passing through a lost dispute. A smoothly drifting sheet can
    otherwise cross the seam and leave an entirely wrong external tail.
    """
    if len(order) < 2:
        return
    votes = {i: np.zeros(patches[i].z.shape, "u1") for i in order}
    veto = {i: np.zeros(patches[i].z.shape, bool) for i in order}
    pairs = []
    credibility = {k: 0.0 for k in order}
    for pos, k in enumerate(order):
        for j in order[:pos]:
            sl = _overlap(patches[k], patches[j])
            if sl is None:
                continue
            a, b = sl
            gap = abs(patches[k].z[a] - patches[j].z[b])
            same = gap <= match
            votes[k][a] += same
            votes[j][b] += same
            overlap = int(np.isfinite(gap).sum())
            if overlap >= 32:
                fraction = float(same.sum()) / overlap
                credibility[k] = max(credibility[k], fraction)
                credibility[j] = max(credibility[j], fraction)
            pairs.append((k, j, a, b))
    for k, j, a, b in pairs:
        dispute = abs(patches[k].z[a] - patches[j].z[b]) > 1.5 * match
        # A near-perfect agreement elsewhere is stronger evidence on a
        # disputed frontier than graph order. Ignore tiny differences.
        weaker = votes[k][a] < votes[j][b]
        if credibility[k] <= credibility[j] + 0.10:
            weaker |= votes[k][a] == votes[j][b]
        veto[k][a] |= dispute & weaker
        veto[j][b] |= dispute & ~weaker

    for k in order:
        patches[k].z[veto[k]] = np.nan
        votes[k].fill(0)
    for k, j, a, b in pairs:
        same = abs(patches[k].z[a] - patches[j].z[b]) <= match
        votes[k][a] += same
        votes[j][b] += same
    for k in order:
        p = patches[k]
        ok = np.isfinite(p.z)
        labels, nc = ndi.label(_quads(ok))
        yes = _quads(votes[k] > 0)
        connected = np.bincount(labels[yes], minlength=nc + 1) > 0
        connected[0] = False
        if nc and not connected.any() and k == order[0]:
            connected[1 + np.argmax(np.bincount(labels.ravel())[1:])] = True
        live = _vertices(connected[labels])
        p.z[~live] = np.nan
        source[k].update(disputed=int(veto[k].sum()), unlinked=int(np.sum(ok & ~live)))
        if np.any(~live & ok) or veto[k].any():
            distance = ndi.distance_transform_edt(np.pad(live, 1))[1:-1, 1:-1]
            p.quality = (np.minimum(distance, 64) / 32).astype("f4")
        else:
            p.quality = np.minimum(p.quality, 2.0)


def _component(patches, match, source, vote=True):
    """Select a coherent connected subset. Enumerating 2**8 sets is sufficient."""
    n = len(patches)
    size = np.array([int(np.isfinite(p.z).sum()) if p.z is not None else 0 for p in patches])
    edges = np.zeros((n, n))
    conflict = np.zeros((n, n), bool)
    pairs = []
    for i, p in enumerate(patches):
        for j in range(i):
            q = patches[j]
            if not (size[i] and size[j]):
                continue
            overlap = _overlap(p, q)
            if overlap is None:
                continue
            a, b = overlap
            diff = abs(p.z[a] - q.z[b])
            both = np.isfinite(diff)
            count = int(both.sum())
            if not count:
                continue
            same = diff <= match
            agree = int(same.sum())
            frac = agree / count
            need = max(6, min(64, int(0.003 * min(size[i], size[j]))))
            if agree >= need and frac >= 0.22 and _quads(same).any():
                edges[i, j] = edges[j, i] = agree * frac
            elif count >= need and frac < 0.10:
                conflict[i, j] = conflict[j, i] = True
            values = np.percentile(diff[both], [50, 95])
            pairs.append(
                dict(
                    pair=[j, i],
                    overlap=count,
                    inliers=agree,
                    fraction=frac,
                    median=float(values[0]),
                    p95=float(values[1]),
                    connected=bool(edges[i, j]),
                    conflict=bool(conflict[i, j]),
                )
            )
    win, chosen = -1.0, []
    for mask in range(1, 1 << n):
        ids = [i for i in range(n) if mask & (1 << i)]
        if not size[ids].all() or conflict[np.ix_(ids, ids)].any():
            continue
        seen = {ids[0]}
        for _ in ids:
            add = {j for i in seen for j in ids if edges[i, j] > 0}
            if add <= seen:
                break
            seen |= add
        if len(seen) != len(ids):
            continue
        # A collection with mutual support outranks every isolated chart.
        weight = float(edges[np.ix_(ids, ids)].sum() / 2)
        value = float(size[ids].sum() + 2 * weight + (size.sum() if len(ids) > 1 else 0))
        if value > win:
            win, chosen = value, ids
    if not chosen:
        raise ValueError("No visible, unambiguous chart with a complete output cell")

    # Grow from the best-supported region. Agreement is local after admission.
    strength = edges[:, chosen].sum(1)
    order = []
    remaining = set(chosen)
    while remaining:
        i = max(remaining, key=lambda j: (float(edges[j, order].sum()), strength[j], size[j], -j))
        order.append(i)
        remaining.remove(i)
    if not vote:
        return order, pairs
    _quarantine(patches, order, match, source)
    for i in chosen:
        p = patches[i]
        for j in chosen:
            if j >= i or not edges[i, j]:
                continue
            q = patches[j]
            a, b = _overlap(p, q)
            d = abs(p.z[a] - q.z[b]) / match
            w = np.where(d < 1.0, (1.0 - d * d) ** 2, 0).astype("f4")
            p.quality[a] += 1.4 * w
            q.quality[b] += 1.4 * w
    return order, pairs


def _binary(old, new, cost, labels, active, block):
    """Minimize a binary seam energy. Fixed labels supply boundary costs."""
    rows, cols = active.shape
    y, x = np.where(active)
    if not len(y):
        return 0
    if block == 1:
        which, count = np.arange(len(y), dtype="i4"), len(y)
    else:
        key = (y // block) * ((cols + block - 1) // block) + x // block
        keys, which = np.unique(key, return_inverse=True)
        count = len(keys)
    node = np.full(active.shape, -1, "i4")
    node[y, x] = which
    # True is the new chart, i.e. source side of the residual network.
    keep = old.copy()
    swap = new.copy()
    src, dst, weight = [], [], []
    for p, q in ((np.s_[:-1, :], np.s_[1:, :]), (np.s_[:, :-1], np.s_[:, 1:])):
        ip, iq = node[p], node[q]
        edge = np.maximum(cost[p], cost[q])
        both = (ip >= 0) & (iq >= 0) & (ip != iq)
        src.append(ip[both])
        dst.append(iq[both])
        weight.append(edge[both])
        for a, b in ((p, q), (q, p)):
            boundary = (node[a] >= 0) & (node[b] < 0) & (labels[b] >= 0)
            keep[a] += edge * (boundary & (labels[b] == 1))
            swap[a] += edge * (boundary & (labels[b] == 0))
    i = np.concatenate(src)
    j = np.concatenate(dst)
    cost0 = np.bincount(which, weights=keep[y, x], minlength=count)
    cost1 = np.bincount(which, weights=swap[y, x], minlength=count)
    w = np.concatenate(weight)
    q = np.arange(count, dtype="i4")
    rows = np.concatenate((i, j, np.full_like(q, count), q))
    cols = np.concatenate((j, i, q, np.full_like(q, count + 1)))
    values = np.rint(np.concatenate((w, w, cost0, cost1)) * 64.0).astype("i4")
    graph = coo_matrix((values, (rows, cols)), shape=(count + 2, count + 2)).tocsr()
    graph.eliminate_zeros()
    result = maximum_flow(graph, count, count + 1)
    residual = graph - result.flow
    residual.eliminate_zeros()
    reachable = breadth_first_order(residual, count, directed=True, return_predecessors=False)
    on = np.zeros(count + 2, bool)
    on[reachable] = True
    labels[y, x] = on[which]
    return int(count)


def _seam(z, q, p, match):
    """A low-cost cut favors coincident profiles over a geometric cross-fade."""
    old, new = np.isfinite(z), np.isfinite(p.z)
    overlap = old & new
    labels = np.where(new, 1, np.where(old, 0, -1)).astype("i1")
    if not overlap.any():
        return new, 0
    diff = np.where(overlap, abs(z - p.z), 0.0)
    # Cut penalties are in units of one pixel's difference of interior quality.
    cost = 1.0 + 2.0 * diff**2 + 96.0 * (diff > match)
    delta = p.quality - q
    a, b = np.maximum(delta, 0.0), np.maximum(-delta, 0.0) + 0.002
    # Aggregate large inner regions first. Refine the interface on native nodes.
    block = max(1, int(np.ceil(np.sqrt(overlap.sum() / 24000.0))))
    peak = _binary(a, b, cost, labels, overlap, block)
    if block > 1:
        split = np.zeros_like(overlap)
        for u, v in ((np.s_[:-1, :], np.s_[1:, :]), (np.s_[:, :-1], np.s_[:, 1:])):
            edge = (labels[u] != labels[v]) & (labels[u] >= 0) & (labels[v] >= 0)
            split[u] |= edge
            split[v] |= edge
        band = ndi.binary_dilation(split, iterations=block + 1) & overlap
        if band.sum() <= 36000:
            peak = max(peak, _binary(a, b, cost, labels, band, 1))
    return labels == 1, peak


def _compose(patches, frame, order, mode, match):
    shape = tuple((frame.shift + 1).astype(int))
    z = np.full(shape, np.nan, "f4")
    quality = np.zeros(shape, "f4")
    owner = np.full(shape, -1, "i1")
    peak = 0
    for i in order:
        p = patches[i]
        if p.z is None:
            continue
        sl = _sl(p.rect)
        if mode == "control":
            # The control uses interior clearance only, without overlap voting.
            use = np.isfinite(p.z) & (p.quality > quality[sl])
        else:
            use, n = _seam(z[sl], quality[sl], p, match)
            peak = max(peak, n)
        z[sl][use] = p.z[use]
        quality[sl][use] = p.quality[use]
        owner[sl][use] = i
    return z, owner, peak


def _projection(frame, p):
    # Local tangent coordinates in score-pixel units and native depth.
    c = p.camera
    origin = frame.center - c.base - c.center - frame.shift @ frame.ax[:2]
    base = origin @ c.ax.T
    base[:2] += c.shift
    return base, frame.ax @ c.ax.T


def _witness(z, patches, frame, order, match):
    """Bit k means chart k physically covers this entire output cell.

    Check all source quads in the bounding rectangle of the four pulled-back
    corners, not just the corners. The pullback is affine on each output
    triangle, so an input hole anywhere inside cannot be bridged.
    """
    witness = np.zeros((z.shape[0] - 1, z.shape[1] - 1), "u1")
    for k in order:
        p = patches[k]
        if p.z is None:
            continue
        close = abs(z[_sl(p.rect)] - p.z) <= match
        iy, ix = np.where(_quads(close))
        iy += p.rect[0]
        ix += p.rect[1]
        base, mat = _projection(frame, p)
        prefix = np.pad((~p.cells).astype("i4"), ((1, 0), (1, 0)))
        prefix.cumsum(0, out=prefix)
        prefix.cumsum(1, out=prefix)
        for start in range(0, len(iy), 16000):
            sl = slice(start, start + 16000)
            i, j = iy[sl], ix[sl]
            lo, hi = np.full((len(i), 2), np.inf), np.full((len(i), 2), -np.inf)
            for u, v in ((0, 0), (1, 0), (0, 1), (1, 1)):
                q = (
                    base[:2] * 0.5
                    + (i + u)[:, None] * mat[0, :2]
                    + (j + v)[:, None] * mat[1, :2]
                    + z[i + u, j + v, None] * (mat[2, :2] * 0.5)
                )
                np.minimum(lo, q, out=lo)
                np.maximum(hi, q, out=hi)
            a = np.floor(lo + 0.0001).astype(int)
            b = np.ceil(hi - 0.0001).astype(int)
            use = ((a >= 0) & (b <= np.asarray(p.cells.shape)) & (b > a)).all(1)
            y0, x0 = a[use].T
            y1, x1 = b[use].T
            holes = prefix[y1, x1] - prefix[y0, x1] - prefix[y1, x0] + prefix[y0, x0]
            witness[i[use][holes == 0], j[use][holes == 0]] |= np.uint8(1 << k)
    return witness


def _incidence(a):
    val = np.zeros((a.shape[0] + 1, a.shape[1] + 1), "i1")
    val[:-1, :-1] += a
    val[1:, :-1] += a
    val[:-1, 1:] += a
    val[1:, 1:] += a
    return val


def _certify(z, owner, witness, max_edge):
    # A TIFXYZ has a vertex validity mask only. Explicitly break a bad
    # quad at a vertex, choosing the one with least loss of nearby support.
    valid = np.isfinite(z)
    initial = int(_quads(valid).sum())
    for axis in (0, 1):
        jump = np.abs(np.diff(z, axis=axis)) > np.sqrt(max_edge**2 - 4.0)
        v = valid.swapaxes(axis, 0)
        v[:-1] &= ~jump.swapaxes(axis, 0)
        v[1:] &= ~jump.swapaxes(axis, 0)
    faces = _quads(valid)
    bad = faces & (witness == 0)
    unsupported = int(bad.sum())
    if unsupported:
        benefit = 5 * _incidence(bad) - _incidence(faces)
        y, x = np.where(bad)
        choices = np.stack([benefit[y + i, x + j] for i, j in ((0, 0), (1, 0), (1, 1), (0, 1))])
        b = choices.argmax(0)
        valid[y + ((b == 1) | (b == 2)), x + (b >= 2)] = False
        faces = _quads(valid)
    labels, count = ndi.label(faces)
    if not count:
        raise ValueError("No complete supported output quad")
    if count > 1:
        largest = np.argmax(np.bincount(labels.ravel())[1:]) + 1
        faces = labels == largest
    valid = _vertices(faces)
    # A ring of surviving vertices may imply an additional face.
    faces = _quads(valid)
    if np.any(faces & (witness == 0)):
        raise ArithmeticError("Unsupported face in merged mesh")
    witness[~faces] = 0
    z[~valid] = np.nan
    owner[~valid] = -1
    return dict(
        raw_quads=initial,
        unsupported_quads=unsupported,
        prefilter_components=int(count),
        quads=int(faces.sum()),
        vertices=int(valid.sum()),
        discarded_quads=initial - int(faces.sum()),
    )


def _rectify(x):
    rounded = np.rint(x)
    return np.where(abs(x - rounded) < 0.0002, rounded, x)


def _indices(rc, shape):
    # Preserve exact integer boundary samples, including the final row.
    ij = np.clip(np.floor(rc).astype(int), 0, np.asarray(shape) - 2)
    u, v = (rc - ij).T
    return ij[:, 0], ij[:, 1], u, v


def _sample(p, loc):
    """Bilinear score with strict nonzero-tap mask and measured normal residual."""
    c = p.camera
    rc = _rectify(loc[:, :2])
    good = ((rc >= 0.0) & (rc < np.array(p.valid.shape))).all(1)
    good &= (rc <= np.array(p.valid.shape) - 1).all(1)
    i, j, u, v = _indices(rc, p.valid.shape)
    out = np.zeros(len(i), "f4")
    for di, dj, w in ((0, 0, (1 - u) * (1 - v)), (1, 0, u * (1 - v)), (0, 1, (1 - u) * v), (1, 1, u * v)):
        z = p.prob[i + di, j + dj]
        hit = w > 0
        good &= ~hit | (p.valid[i + di, j + dj] & np.isfinite(z))
        out += np.where(hit, z, 0.0) * w

    i, j, u, v = _indices(rc * 0.5, p.grid.shape[:2])
    height = np.zeros(len(i), float)
    for di, dj, w in (
        (0, 0, 1 - np.maximum(u, v)),
        (1, 0, np.maximum(u - v, 0.0)),
        (0, 1, np.maximum(v - u, 0.0)),
        (1, 1, np.minimum(u, v)),
    ):
        h = (p.grid[i + di, j + dj] - c.center) @ c.ax[2]
        height += np.where(w > 0, h, 0.0) * w
    return out, good, abs(height - loc[:, 2])


def _read(z, owner, witness, patches, frame, order, limit):
    """Pull the native reader values back through the finished surface."""
    shape = tuple(2 * np.array(z.shape) - 1)
    out = np.zeros(shape, "f4")
    best = np.full(shape, np.inf, "f4")
    sources = np.full(shape, -1, "i1")
    total, disagreement = 0, 0.0
    for k in order:
        p = patches[k]
        if not p.rect:
            continue
        bit = np.uint8(1 << k)
        base, matrix = _projection(frame, p)
        y0, x0, y1, x1 = p.rect
        xr = np.arange(2 * x0, 2 * x1 - 1)
        ix = np.minimum(xr // 2, z.shape[1] - 2)
        for start in range(2 * y0, 2 * y1 - 1, 24):
            yr = np.arange(start, min(start + 24, 2 * y1 - 1))
            iy = np.minimum(yr // 2, z.shape[0] - 2)
            r, c = np.where((witness[iy[:, None], ix] & bit) != 0)
            if not len(r):
                continue
            i, j, y, x = iy[r], ix[c], yr[r], xr[c]
            u, v = (y - 2 * i) * 0.5, (x - 2 * j) * 0.5
            h = (
                (1 - np.maximum(u, v)) * z[i, j]
                + np.maximum(u - v, 0.0) * z[i + 1, j]
                + np.minimum(u, v) * z[i + 1, j + 1]
                + np.maximum(v - u, 0.0) * z[i, j + 1]
            )
            loc = base + np.column_stack((y, x, h)) @ matrix
            value, ok, distance = _sample(p, loc)
            ok &= distance <= limit
            overlap = ok & np.isfinite(best[y, x])
            if overlap.any():
                total += int(overlap.sum())
                disagreement += float(abs(out[y[overlap], x[overlap]] - value[overlap]).sum(dtype=float))
            priority = distance + 0.75 * (owner[y // 2, x // 2] != k)
            take = ok & (priority < best[y, x])
            key = y[take], x[take]
            out[key] = value[take]
            best[key] = priority[take]
            sources[key] = k
    valid = sources >= 0
    counts = np.bincount(sources[valid], minlength=len(patches))
    return (
        valid,
        out,
        dict(
            score_pixels=int(valid.sum()),
            reader_pixels_by_source=counts.tolist(),
            reader_overlap_checks=total,
            reader_pair_mae=(disagreement / total if total else None),
        ),
    )


def _depth(p, i, j):
    y, x = i - p.rect[0], j - p.rect[1]
    ok = (y >= 0) & (x >= 0) & (y < p.z.shape[0]) & (x < p.z.shape[1])
    out = np.full(y.shape, np.nan, "f4")
    out[ok] = p.z[y[ok], x[ok]]
    return out


def _seams(z, owner, patches):
    mismatch, lengths = [], []
    table = np.zeros((len(patches), len(patches)), int)
    for di, dj in ((1, 0), (0, 1)):
        a = owner[: owner.shape[0] - di, : owner.shape[1] - dj]
        b = owner[di:, dj:]
        y, x = np.where((a != b) & (a >= 0) & (b >= 0))
        if not len(y):
            continue
        aa, bb = a[y, x], b[y, x]
        np.add.at(table, (np.minimum(aa, bb), np.maximum(aa, bb)), 1)
        lengths.append(np.hypot(2.0, z[y, x] - z[y + di, x + dj]))
        for yy, xx, other in ((y, x, bb), (y + di, x + dj, aa)):
            for k in np.unique(other):
                idx = other == k
                d = abs(z[yy[idx], xx[idx]] - _depth(patches[k], yy[idx], xx[idx]))
                mismatch.append(d[np.isfinite(d)])

    def stats(parts):
        if not parts or not sum(map(len, parts)):
            return None
        a = np.concatenate(parts)
        return dict(
            n=len(a), median=float(np.median(a)), p95=float(np.percentile(a, 95)), max=float(a.max())
        )

    return dict(
        seam_edges=int(table.sum()),
        seam_pairs=table.tolist(),
        seam_length=stats(lengths),
        seam_depth_gap=stats(mismatch),
    )


def _world(z, frame):
    grid = np.empty(z.shape + (3,), "f4")
    a = frame.center - frame.shift @ frame.ax[:2]
    columns = a + 2.0 * np.arange(z.shape[1])[:, None] * frame.ax[1]
    for i in range(0, len(z), 32):
        rows = np.arange(i, min(i + 32, len(z)))
        grid[rows] = columns + (2.0 * rows[:, None, None]) * frame.ax[0] + z[rows, :, None] * frame.ax[2]
    return grid


def merge(charts, *, mode="robust", match=3.5, max_edge=6.4, reader_limit=2.0, max_pixels=1_250_000):
    """Return one editable relief and native-pitch reader raster.

    Each entry is (camera, local_sheet, valid, prob). Camera fields are base,
    center, ax and shift, as in Ink Box. An ink_link.Box is also accepted
    in the camera slot. All entries must come from the same acquisition.
    'control' picks the furthest interior sample and applies exactly the
    same cell/reader support checks. 'robust' admits a consistent subset,
    gives priority to local consensus and cuts seams by binary max flow.
    Thresholds are native voxels. Input order breaks exact ties.
    """
    charts = list(charts)
    if mode not in ("control", "robust") or not 1 <= len(charts) <= 8:
        raise ValueError("Provide 1 to 8 ordered charts and a known mode")
    if not (0 < reader_limit <= match and max_edge > 2 and np.isfinite([match, max_edge]).all()):
        raise ValueError("Check match, reader limit and edge cap")
    ids = set()
    for c, *_ in charts:
        uid = c.get("volume_id") if isinstance(c, dict) else getattr(c, "uid", None)
        if uid:
            ids.add(uid)
    if len(ids) > 1:
        raise ValueError("Mixed acquisitions")

    patches = [_patch(k, item, max_edge) for k, item in enumerate(charts)]
    frame = _frame(patches, max_pixels)
    source = [_raster(p, frame) for p in patches]
    selected, pairs = _component(patches, match, source, vote=(mode == "robust"))
    order = selected if mode == "robust" else [i for i, row in enumerate(source) if row["vertices"]]
    z, owner, peak = _compose(patches, frame, order, mode, match)
    witness = _witness(z, patches, frame, order, match)
    report = _certify(z, owner, witness, max_edge)
    report.update(_seams(z, owner, patches))
    for k, p in enumerate(patches):
        source[k]["used_vertices"] = int(np.sum(owner == k))
        p.quality = None
        p.z = None
    valid, prob, info = _read(z, owner, witness, patches, frame, order, reader_limit)
    report.update(info)
    report.update(
        mode=mode,
        shape=list(z.shape),
        order=order,
        sources=source,
        pairs=pairs,
        excluded=sorted(set(range(len(patches))) - set(order)),
        peak_cut_nodes=peak,
        center_zyx=frame.center.tolist(),
        axes=frame.ax.tolist(),
        match=float(match),
        max_edge=float(max_edge),
        reader_limit=float(reader_limit),
    )
    return Merged(_world(z, frame), valid, prob, owner, frame, report)
