# SPDX-License-Identifier: MIT
"""Deterministic geometry tests. Requires compiled rays.so, never loads data."""
import math
import resource
import sys
import time

import numpy as np
from .bridge import Bridge, all_pair_score


def plane(h, w, z, step=20, dx=0, dy=0):
    a = np.empty((h, w, 3), "f")
    a[..., 0] = np.arange(w)*step+dx
    a[..., 1] = (np.arange(h)*step+dy)[:, None]
    a[..., 2] = z
    return a


def sites(h, w, z):
    p = plane(h, w, z, 1)
    n = np.broadcast_to(np.array([0, 0, 1], "f"), (h*w, 3))
    return p.reshape(-1, 3), n


def planar():
    a = plane(3, 4, 12)
    p = np.array([[0, 0, 10], [40, 40, 9], [33, 40, 16], [22, 31, 15],
                  [100, 100, 11], [10, 10, 7.999], [20, 20, 14]], float)
    n = np.tile([0., 0., 1.], (len(p), 1))
    n[-1] = 0.
    c = a[..., 0]/100+a[..., 1]/100
    with Bridge(p, n) as r:
        r.add(a, confidence=c)
        assert r.grids[0]["pieces"] == 1
        assert r.grids[0]["area_voxel2"] == 2400
        assert np.all(r.accepted() == [1, 1, 1, 1, 0, 0, 0])
        assert r.report()["normal_ok"] == 6
        np.testing.assert_allclose(r.project()[:4, 2], 12)
        np.testing.assert_allclose(r.hits["u"][:4], p[:4, 0]/20)
        np.testing.assert_allclose(r.hits["v"][:4], p[:4, 1]/20)
        np.testing.assert_allclose(r.hits["confidence"][:4], p[:4, :2].sum(1)/100, atol=1e-6)
        assert r.accepted(min_confidence=.6).sum() == 2
        assert np.all(np.isnan(r.project()[4:]))
        # Duplicate even if the second chart is reversed or has no confidence.
        r.add(a, confidence=np.zeros_like(c), face=-1)
        assert r.report()["nearest_ambiguous"] == 4
        assert not r.accepted(unsigned=True, min_confidence=.5).any()


def guard_and_sign():
    p, n = sites(31, 31, 100)
    for offsets in [(7, 0), (0, 7), (0, -6), (-6, 0), (0, 13)]:
        with Bridge(p, n) as r:
            for d in offsets:
                r.add(plane(3, 3, 100+d))
            assert r.accepted(guard=6).all() == (6 not in map(abs, offsets))
            assert r.accepted(guard=12).all() == (13 in offsets)
            np.testing.assert_allclose(r.hits["t"], 0)
    with Bridge(p, n) as r:
        r.add(plane(3, 3, 100)[:, ::-1])
        assert r.report()["wrong_face"] == 31**2
        assert r.accepted(unsigned=True).all()
        assert not r.accepted().any()


def intersections():
    # A ray in the plane of a second sheet hits a continuum of locations.
    p = np.array([[10, 10, 10], [10, 23, 10], [10, 25, 10]])
    n = np.tile([0, 0, 1], (3, 1))
    with Bridge(p, n) as r:
        r.add(plane(3, 3, 10))
        vertical = plane(2, 2, 10)[..., [2, 1, 0]]
        r.add(vertical)
        assert np.array_equal(r.accepted(), [False, True, True])
        assert r.hits["grazing"][0] == 0
    # ±4 doubles, measured along the actual tilted unit ray.
    a = plane(3, 3, 50)
    a[..., 2] += .5*a[..., 0]+.25*a[..., 1]
    normal = np.array([-.5, -.25, 1.])
    normal /= np.linalg.norm(normal)
    q = np.array([[13, 27, 63.25], [17, 7, 60.25], [13, 27, 63.25]])
    n = np.tile(normal, (3, 1))
    p = q - np.array([[4], [-4], [4.0001]])*n
    with Bridge(p, n) as r:
        r.add(a)
        np.testing.assert_allclose(r.hits["t"], [4, -4, 4.0001], atol=1.e-10)
        np.testing.assert_allclose(r.hits["min_cos"], 1.)
        assert np.array_equal(r.accepted(), [True, True, False])
        np.testing.assert_allclose(r.project()[:2], q[:2])
    # The same connected piece folds over itself. Its two hits must stay distinct.
    a = plane(2, 4, 10)
    a[..., 0] = [0, 20, 20, 0]
    a[..., 2] = [10, 10, 13, 13]
    p, n = sites(11, 11, 10)
    with Bridge(p, n) as r:
        r.add(a)
        assert r.grids[0]["pieces"] == 1
        assert r.report()["ambiguous"] == 121
        assert r.report()["accepted"] == 0


def component_tests():
    p,n = sites(41,81,10)
    grid = plane(3,5,10)
    known = np.ones((41,81), bool)
    with Bridge(p, n) as r:
        r.add(grid)
        t = r.track(known, voxel_um=1000.)
        assert t["reference_mm2"] == t["linked_mm2"] == t["largest_mm2"] == t["outer_eighths_mm2"] == 3200.
        assert t["same_region_pair_probability"] == 1.
        uv = np.stack(np.where(known)[::-1], axis=1)
        order = np.random.default_rng(42).permutation(len(p))
        sparse = r.track_sites(uv[order], order, voxel_um=1000.)
        assert sparse == {k:v for k,v in t.items() if k != "outer_eighths_mm2"}
        # Keeping an empty gap is critical even for widely separated UV islands.
        uv[uv[:, 0] > 40, 0] += 10000
        sparse = r.track_sites(uv, np.arange(len(uv)), voxel_um=1000.)
        assert sparse["largest_mm2"] == 1600.
        assert sparse["linked_mm2"] == 3160.
        assert sparse["regions"] == 2
        try:
            r.track_sites(uv[[0,0]], np.array([0,1]))
        except ValueError:
            pass
        else:
            raise AssertionError("Repeated UV accepted")
    with Bridge(p, n) as r:
        mask = np.ones(grid.shape[:2], bool)
        mask[:, 2] = False
        r.add(grid, mask)
        assert r.grids[0]["pieces"] == 2
        t = r.track(known, voxel_um=1000.)
        assert t["reference_mm2"] == 3200.
        assert t["linked_mm2"] == 1600.
        assert t["largest_mm2"] == 800.
        assert t["same_region_pair_probability"] == 0.125
        assert not t["outer_eighths_mm2"]
    with Bridge(p,n) as r:
        # All rays in the reference panel hit, but two distinct sheets meet.
        r.add(plane(3, 3, 10))
        r.add(plane(3, 3, 10, dx=41))
        assert r.accepted().all()
        t = r.track(known, voxel_um=1000.)
        assert t["reached_mm2"] == 3200.
        assert t["linked_mm2"] == 3160.
        assert t["largest_mm2"] == 1600.
        assert not t["outer_eighths_mm2"]
    with Bridge(p,n) as r:
        # An implausibly compressed grid is over 4x distorted in chart space.
        r.add(plane(3, 21, 10, step=4) * [1, 5, 1])
        assert r.accepted().all()
        assert r.track(known)["linked_quads"] == 0
    with Bridge(p,n) as r:
        # The grid components touch at just one knot.
        valid = np.array([[1,1,0],[1,1,1],[0,1,1]])
        r.add(plane(3,3,10), valid)
        assert r.grids[0]["pieces"] == 2
        assert r.report()["ambiguous"] == 1
    with Bridge(p,n) as r:
        invalid = plane(2, 4, 10)
        invalid[..., 0] = [0, 50, 50, 70]
        invalid[0,-1] = -1
        r.add(invalid)
        assert r.grids[0]["valid_quads"] == 0
        assert r.track(known)["regions"] == 0


def score_tests():
    s = all_pair_score([1,1,0,0], [1.,0.,1.,0.], [1,0,1,1])
    assert (s["pairs"],s["supported_pairs"]) == (4,2)
    assert s["supported_auc"] == .75 and s["valid_wins_per_all_pairs"] == .375
    s = all_pair_score([1,0], [1.,0.], [0,1])
    assert s["supported_auc"] is None and s["valid_wins_per_all_pairs"] == 0


def scale_test(h=384,w=768):
    # Dense 294,912-site synthetic panel, with flanking sheets outside 12 voxels.
    p, n = sites(h, w, 1000)
    known = np.ones((h, w), bool)
    begin = time.monotonic()
    with Bridge(p, n) as r:
        for offset in range(-60,61,20):
            r.add(plane(21,40,1000+offset))
        t = r.track(known, voxel_um=1000.)
        assert t["largest_mm2"] == (h-1)*(w-1)
        assert t["outer_eighths_mm2"] == (h-1)*(w-1)
    print("rays", len(p), "seconds", round(time.monotonic()-begin,3))


def solve_brute():
    rng = np.random.default_rng(7460)
    p = rng.uniform([0, 0, 45], [155, 124, 68], size=(800, 3))
    n = rng.uniform([-.8, -.8, -1.], [.8, .8, 1.], size=p.shape)
    n /= np.linalg.norm(n, axis=1, keepdims=True)
    triangles = []
    signs = []
    with Bridge(p, n) as r:
        for i, face in enumerate((1, -1, 1)):
            a = plane(7, 9, 48+i*7, dx=3, dy=2).astype(float)
            a[..., 2] += rng.uniform(-5., 5., size=a.shape[:2])
            a[..., :2] += rng.uniform(-1., 1., size=a[..., :2].shape)
            mask = rng.random(a.shape[:2]) > .05
            r.add(a, valid=mask, face=face)
            for row, col in np.ndindex(6, 8):
                if not mask[row:row+2, col:col+2].all():
                    continue
                tl, tr, bl, br = a[row:row+2, col:col+2].reshape(4,3)
                triangles.extend([[tl, tr, br], [tl, br, bl]])
                signs.extend([face, face])
        aa, b, c = np.stack(triangles).swapaxes(0, 1)
        edges = np.stack([b-aa, c-aa], axis=-1)
        face_normals = np.cross(b-aa, c-aa)
        face_normals *= (np.asarray(signs)/np.linalg.norm(face_normals, axis=1))[:, None]
        hits = 0
        for row, point, normal in zip(r.hits, p, n):
            mat = np.concatenate([edges, -np.broadcast_to(normal, aa.shape)[..., None]], axis=2)
            v, w, t = np.linalg.solve(mat,(point-aa)[..., None])[..., 0].T
            index = np.flatnonzero((v>=0)&(w>=0)&(v+w<=1)&(np.abs(t)<=12))
            ids = index[np.argsort(np.abs(t[index]))]
            if not len(ids):
                assert np.isinf(row["t"])
                continue
            hits += 1
            first = ids[0]
            assert abs(row["t"]-t[first]) < 1.e-9
            assert abs(row["min_cos"]-np.dot(face_normals[first], normal)) < 1.e-10
            if len(ids) == 1:
                assert np.isinf(row["second"])
            else:
                assert abs(row["second"]-abs(t[ids[1]])) < 1.e-9
    print("verified independent ray solutions", len(p), "hits", hits, "triangles", len(aa))


if __name__ == "__main__":
    solve_brute()
    planar()
    guard_and_sign()
    intersections()
    component_tests()
    score_tests()
    if "--scale" in sys.argv:
        scale_test()
    print("passed", "peak_KiB", resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
