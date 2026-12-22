# SPDX-License-Identifier: MIT
"""Fixed-surface geometry audit. Coordinates and normals are *native XYZ*.

Build once alongside this file:
    cc -std=c99 -O3 -ffp-contract=off -fPIC -shared rays.c -o rays.so -lm

The sign convention is +d(column) cross +d(row) for each predicted mesh.
Set face=-1 only if the export convention is reversed. Do this before scoring.
Input charts are triangulated along their top-left to bottom-right diagonal.
The projections use all triangles within a symmetric search interval. Two
exports of the same sheet are competing hypotheses. Only geometrically
coincident hits with matching continuous UV on the *same connected piece*
are coalesced. At an edge both incident faces must pass. Numerical tie
tolerance on distances and UV coordinates is 1e-7. The caller must not
change any of the arrays on the Bridge object after construction.
"""
import ctypes as C
from pathlib import Path
import math
import numpy as np


HIT = np.dtype([(name, "f8") for name in
                ("t", "u", "v", "second", "grazing", "min_cos", "max_cos", "confidence")]
               + [("chart", "i4"), ("piece", "i4")], align=True)
EPS = 1.e-7
COS = math.sqrt(0.5)
P, I, D = C.c_void_p, C.c_int, C.c_double


def _library():
    lib = C.CDLL(str(Path(__file__).with_name("rays.so").resolve()))
    lib.bridge_itemsize.restype = C.c_size_t
    if lib.bridge_itemsize() != HIT.itemsize:
        raise ValueError("Check rays.so ABI")
    lib.bridge_index.argtypes = [P, P, P, I, D]
    lib.bridge_index.restype = P
    lib.bridge_free.argtypes = [P]
    lib.bridge_free.restype = None
    lib.bridge_grid.argtypes = [P, P, P, P, I, I, D, I, I, P]
    lib.bridge_grid.restype = I
    lib.bridge_track.argtypes = [P, I, I, P, P, P, P]
    lib.bridge_track.restype = I
    return lib


def _shape(shape):
    if len(shape) != 2 or min(shape) < 2 or math.prod(shape) > 2**30:
        raise ValueError("Require a two-dimensional grid at least 2 by 2")


def _bitmask(values, shape):
    a = np.asarray(values)
    if a.shape != shape or a.dtype.kind not in "biuf" or not np.isfinite(a).all() or (a < 0).any():
        raise ValueError("Check mask")
    return np.ascontiguousarray(a != 0, "u1")


def _fraction(a, b):
    return float(a / b) if b else None


class Bridge:
    """Supply sites, stream all candidate grids, then query reach and ownership.

    With the default guard, intersections farther than 12 voxels are not
    retained. hits["t"] holds the closest signed offset, including rejected
    intersections. Use accepted() before consuming any projected samples.
    """

    def __init__(self, xyz, normals, max_guard=12.0):
        self.lib = _library()
        self.ctx = None
        self.xyz = np.array(xyz, dtype="f8", order="C", copy=True)
        self.n = np.array(normals, dtype="f8", order="C", copy=True)
        self.max_guard = float(max_guard)
        if not (0 < self.max_guard <= 128 and self.xyz.ndim == 2 and
                self.xyz.shape == self.n.shape and self.xyz.shape[1] == 3 and
                0 < len(self.xyz) <= 2**28 and np.isfinite(self.xyz).all() and
                self.xyz.min() >= 0 and self.xyz.max() < 1.e7):
            raise ValueError("Check native XYZ query positions, normals and search interval")
        # A missing/degenerate normal is counted as a miss, never silently dropped.
        length = np.sqrt(np.einsum("ij,ij->i", self.n, self.n))
        self.good = np.isfinite(length) & (np.abs(length - 1) <= 1.e-3)
        self.n[~self.good] = (1, 0, 0)
        length[~self.good] = 1
        self.n /= length[:, None]
        self.hits = np.empty(len(self.xyz), HIT)
        self.grids = []
        self.ctx = self.lib.bridge_index(self.xyz.ctypes.data, self.n.ctypes.data,
                                         self.hits.ctypes.data, len(self.xyz), self.max_guard)
        if not self.ctx:
            raise MemoryError("Could not index rays")

    def __enter__(self):
        return self

    def close(self):
        if self.ctx:
            self.lib.bridge_free(self.ctx)
            self.ctx = None

    def __exit__(self, *exc):
        self.close()

    def __del__(self):
        if getattr(self, "ctx", None):
            self.close()

    def add(self, xyz, valid=None, confidence=None, *, face=1, pitch=20.0):
        """Add one TIFXYZ, retaining every valid hypothesis regardless of confidence."""
        if not self.ctx:
            raise RuntimeError("Index already closed")
        a = np.ascontiguousarray(xyz, "f8")
        if a.ndim != 3 or a.shape[-1] != 3 or face not in [-1, 1] or not (0 < pitch <= 128):
            raise ValueError("Check native XYZ grid, sign and nominal pitch")
        shape = a.shape[:2]
        _shape(shape)
        if np.any(a > 1.e7):
            raise ValueError("Grid outside native coordinate range")
        active = np.ones(shape, "u1") if valid is None else _bitmask(valid, shape)
        cptr = None
        if confidence is not None:
            c = np.ascontiguousarray(confidence, "f8")
            if c.shape != shape:
                raise ValueError("Check per-vertex confidence shape")
            cptr = c.ctypes.data
        stats = np.zeros(4, "f8")
        key = len(self.grids)
        status = self.lib.bridge_grid(self.ctx, a.ctypes.data, active.ctypes.data,
                                      cptr, *shape, pitch, key, int(face), stats.ctypes.data)
        if status:
            raise MemoryError("Too many cells")
        self.grids.append(dict(chart=key, face=int(face), pitch=float(pitch),
                               complete_quads=int(stats[0]), valid_quads=int(stats[1]),
                               area_voxel2=float(stats[2]), pieces=int(stats[3])))
        return key

    def masks(self, depth=4., guard=6., cosine=COS):
        if not (0 <= depth <= guard <= self.max_guard and 0 < cosine <= 1):
            raise ValueError("Require depth <= guard <= search interval, and 0 < cosine <= 1")
        h = self.hits
        near = self.good & (np.abs(h["t"]) <= depth + EPS)
        ambiguous = self.good & (h["second"] <= guard + EPS)
        grazing = self.good & (h["grazing"] <= guard + EPS)
        single = near & ~ambiguous & ~grazing
        forward = single & (h["min_cos"] >= cosine - 1.e-10)
        reverse = single & (h["max_cos"] <= -cosine + 1.e-10)
        return dict(normal_ok=self.good, near=near, ambiguous=ambiguous, grazing=grazing,
                    unique=single, oblique=single & ~(forward | reverse), wrong_face=reverse,
                    either_face=forward | reverse, accepted=forward)

    def accepted(self, depth=4., guard=6., cosine=COS, *, unsigned=False, min_confidence=None):
        keep = self.masks(depth, guard, cosine)["either_face" if unsigned else "accepted"]
        if min_confidence is not None:
            conf = self.hits["confidence"]
            keep = keep & np.isfinite(conf) & (conf >= min_confidence)
        return keep

    def project(self, **kw):
        """Return Nx3 XYZ for accepted sites, NaN otherwise. UV are knot units."""
        live = self.accepted(**kw)
        t = np.where(live, self.hits["t"], np.nan)
        return self.n * t[:, None] + self.xyz

    def report(self, selection=None, ink=None, *, guard=6., depth=4., cosine=COS):
        """Labels enter only after geometry. Every selected site stays in the divisor."""
        use = np.ones(len(self.xyz), bool) if selection is None else _bitmask(
            selection, (len(self.xyz),)).view(bool)
        flags = self.masks(depth, guard, cosine)
        n = int(use.sum())
        out = {k: int((a & use).sum()) for k, a in flags.items()}
        ok = flags["accepted"] & use
        denom = int(ok.sum())
        kept = self.hits["piece"][ok]
        counts = np.unique(kept, return_counts=True)[1]
        largest = int(counts.max(initial=0))
        out.update(n=n, coverage=_fraction(denom, n), pieces=len(counts),
                   largest_piece_sites=largest, largest_piece_fraction=_fraction(largest, n),
                   accepted_within_2=int((ok & (np.abs(self.hits["t"]) <= 2 + EPS)).sum()),
                   nearest_ambiguous=int((use & flags["near"] & (flags["ambiguous"] | flags["grazing"])).sum()))
        if ink is not None:
            y = _bitmask(ink, (len(self.xyz),)).view(bool)
            for k, group in [("ink", y), ("blank", ~y)]:
                total, reached = int((use & group).sum()), int((ok & group).sum())
                out[k] = dict(n=total, reached=reached, coverage=_fraction(reached, total))
        return out

    def track(self, known, voxel_um=9.362, **kw):
        """Panel queries must be flattened in NumPy row order over known==True.

        Sum reference areas of complete known quads. A reached quad requires
        all four sites accepted, the same material component at every corner,
        and each projected edge in XYZ and nominal chart coordinates at most
        4 times max(1, reference edge length). Connected regions share edges.
        """
        if not self.ctx:
            raise RuntimeError("Index already closed")
        shape = np.shape(known)
        _shape(shape)
        known = _bitmask(known, shape).view(bool)
        if known.sum() != len(self.xyz) or not np.isfinite(voxel_um) or voxel_um <= 0:
            raise ValueError("Check panel support and voxel pitch")
        index = np.full(shape, -1, "i4")
        index[known] = np.arange(len(self.xyz), dtype="i4")
        return self._track(index, voxel_um, kw)

    def track_sites(self, uv, ids, voxel_um=9.362, **kw):
        """Sparse reference UV=(column,row) and their zero-based query IDs.

        A missing row/column must leave at least one full gap. Collapsing
        larger empty gaps to a single row preserves all quad adjacencies.
        Spans are omitted since column fractions would change on collapse.
        """
        p = np.asarray(uv)
        ids = np.asarray(ids)
        if (p.dtype.kind not in "iu" or ids.dtype.kind not in "iu" or ids.ndim != 1
                or len(ids) == 0 or p.shape != (len(ids), 2) or not self.ctx
                or int(p.min()) < 0 or int(p.max()) >= 2**31
                or ids.min() < 0 or ids.max() >= len(self.xyz) or len(np.unique(ids)) != len(ids)
                or not np.isfinite(voxel_um) or voxel_um <= 0):
            raise ValueError("Check sparse reference coordinates or site IDs")

        def collapse(col):
            pos, inv = np.unique(col.astype("i8"), return_inverse=True)
            steps = np.r_[0, np.minimum(2, np.diff(pos))]
            return np.cumsum(steps)[inv]

        i, j = collapse(p[:, 1]), collapse(p[:, 0])
        shape = max(int(i.max())+1, 2), max(int(j.max())+1, 2)
        if math.prod(shape) > 1000000:
            raise ValueError("Use a smaller sparse reference panel")
        index = np.full(shape, -1, "i4")
        index[i, j] = ids
        if not np.array_equal(index[i, j], ids):
            raise ValueError("Repeated reference UV")
        report = self._track(index, voxel_um, kw)
        del report["outer_eighths_mm2"]
        return report

    def _track(self, index, voxel_um, kw):
        shape = index.shape
        pitches = np.asarray([a["pitch"] for a in self.grids], dtype="f8")
        live = np.ascontiguousarray(self.accepted(**kw), "u1")
        stats = np.zeros(9, "f8")
        rc = self.lib.bridge_track(self.ctx, *shape, index.ctypes.data, live.ctypes.data,
                                   pitches.ctypes.data, stats.ctypes.data)
        if rc:
            raise MemoryError("Cannot measure reference quads")
        ref, count, reached, linked, quads, pieces, largest, squares, span = stats
        mm2 = float(voxel_um / 1000.)**2
        return dict(total_quads=int(count), linked_quads=int(quads), regions=int(pieces),
                    reference_mm2=float(mm2*ref), reached_mm2=float(mm2*reached),
                    linked_mm2=float(mm2*linked), largest_mm2=float(mm2*largest),
                    largest_fraction=_fraction(largest, ref), linked_fraction=_fraction(linked, ref),
                    same_region_pair_probability=_fraction(squares, ref*ref),
                    outer_eighths_mm2=float(mm2*span))


def all_pair_score(ink, scores, accepted):
    """Reward an ink vs blank pair only if both were usable. Ties give half credit."""
    y = np.asarray(ink, bool)
    s = np.asarray(scores, float)
    live = np.asarray(accepted, bool)
    if not (y.ndim == 1 and y.shape == live.shape == s.shape):
        raise ValueError("Expected three equal vectors")
    live = live & np.isfinite(s)
    a, b = s[live & y], np.sort(s[live & ~y])
    if not (y.any() and (~y).any()):
        raise ValueError("Both classes required")
    total = int(y.sum()) * int((~y).sum())
    pairs = len(a) * len(b)
    victory = .5 * (np.searchsorted(b, a, "left") + np.searchsorted(b, a, "right")).sum(dtype=np.float64)
    return dict(pairs=total, supported_pairs=pairs, supported_auc=_fraction(victory, pairs),
                valid_wins_per_all_pairs=float(victory / total))
