"""Reopen only the selected evaluation targets and inspect triangle intersections.

Run on the evaluation side only. Never pass the resulting XYZ arrays or any
target diagnostics to reconstruction. All coordinates remain in memory.
"""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from .regions import ROOT, VOLUMES, coordinates, dot, encode, geometry, guides, norm, sha, source_files


def target(case, catalog, cache, local=(), fetch=False):
    """Recover a selected pitch-20 target using the inclusive vertex bounds."""
    scroll, key = case["scroll"], case["segment"]
    data = source_files(scroll, key, catalog[scroll][key], cache, local, fetch)
    i, j, m = case["row"], case["column"], case["cells_per_side"]+1
    xyz = coordinates(scroll, data)[i:i+m, j:j+m]
    if xyz.shape != (m, m, 3) or sha(np.ascontiguousarray(xyz, dtype="<f4").tobytes()) != case["grid_sha256"]:
        raise ValueError(f"{key}: target grid mismatch")
    if sha(encode(guides(case, xyz))) != case["guides_sha256"]:
        raise ValueError(f"{key}: guide digest mismatch")
    if not geometry(xyz, VOLUMES[scroll][2]).good.all():
        raise ValueError(f"{key}: invalid reference face")
    return xyz


def candidates(xyz):
    """Use spheres and boxes to restrict the triangle pairs requiring checks."""
    grid = np.arange(xyz.shape[0]*xyz.shape[1]).reshape(xyz.shape[:2])
    p, q = grid[:-1, :-1], grid[:-1, 1:]
    r, s = grid[1:, :-1], grid[1:, 1:]
    idx = np.stack((p, q, s, p, s, r), -1).reshape(-1, 3)
    triangles = xyz.reshape(-1, 3)[idx]
    centers = triangles.mean(1)
    radius = norm(triangles-centers[:, None]).max(1)
    pairs = cKDTree(centers).query_pairs(2*radius.max()+1e-8, output_type="ndarray")
    lo, hi = triangles.min(1), triangles.max(1)
    a, b = pairs.T
    possible = ((lo[a] <= hi[b]+1e-8) & (lo[b] <= hi[a]+1e-8)).all(1)
    a, b = a[possible], b[possible]
    separate = (idx[a, :, None] != idx[b, None, :]).all((1, 2))
    return triangles[a[separate]], triangles[b[separate]]


def possible_intersections(a, b):
    """Separating-axis check for nondegenerate triangles, including coplanar pairs.

    Tolerance is 1e-8 voxel on unit axes. Results are potential contacts.
    This floating-point test does not certify geometric validity.
    """
    u = np.roll(a, -1, axis=1)-a
    v = np.roll(b, -1, axis=1)-b
    n1, n2 = np.cross(u[:, 0], u[:, 1]), np.cross(v[:, 0], v[:, 1])
    axes = [n1, n2]
    axes.extend(np.cross(n1, edge) for edge in u.transpose(1, 0, 2))
    axes.extend(np.cross(n2, edge) for edge in v.transpose(1, 0, 2))
    axes.extend(np.cross(x, y) for x in u.transpose(1, 0, 2) for y in v.transpose(1, 0, 2))
    keep = np.ones(len(a), dtype=bool)
    for axis in axes:
        axis /= np.maximum(norm(axis), 1e-12)[:, None]
        pa = dot(a, axis[:, None, :])
        pb = dot(b, axis[:, None, :])
        keep &= (pa.max(1)+1e-8 >= pb.min(1)) & (pb.max(1)+1e-8 >= pa.min(1))
    return keep


def audit(xyz, um):
    """Report contacts and area sensitivity to the diagonal convention."""
    a, b = candidates(xyz)
    inverse = geometry(xyz[:, ::-1], (100000,)*3).area.sum()*(um/10000.)**2
    return dict(possible_contacts=int(possible_intersections(a, b).sum()),
                tested_pairs=len(a), alternate_diagonal_cm2=round(float(inverse), 8))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--selection", type=Path, required=True)
    parser.add_argument("--cache", type=Path, default=Path("cache/mesh"))
    parser.add_argument("--local", type=Path, action="append", default=[])
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    sources = (ROOT / "sources.json").read_bytes()
    selection = json.loads(args.selection.read_bytes())
    if sha(sources) != selection["sources_sha256"]:
        raise ValueError("Source list changed")
    result = {}
    for key, case in selection["cases"].items():
        xyz = target(case, json.loads(sources), args.cache, args.local, args.fetch)
        result[key] = audit(xyz, case["voxel_um"])
    print(encode(result).decode(), end="")


if __name__ == "__main__":
    main()
