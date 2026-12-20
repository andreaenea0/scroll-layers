"""Reconstruct the original studies, preserving source geometry and label IDs."""

import gzip
import hashlib
from io import BytesIO
import json

import numpy as np
from scipy.ndimage import gaussian_filter1d, map_coordinates
from scipy.sparse.csgraph import connected_components, dijkstra
from scipy.spatial import cKDTree
from skimage.morphology import skeletonize
import tifffile

from .common import BASE, HERE, PARIS, PINS, S3, cached, digest, encode


SCANS = {
    "PHerc0841": ("20260220213127-w00", "20250821151531-9.366um", "1.2m-113keV"),
    "PHerc0009B": ("20250510172639", "20250521125136-8.640um", "1.2m-116keV"),
}
MASKS = BASE + "volumetric-instance-labels/instance-labels-harmonized/"
CUBES = ("01744_02000_04048", "01744_02000_04304")
ORIGIN = np.array([4048, 2000, 1744])  # XYZ, filenames use Z_Y_X
HASHES = {s.split()[1]: s.split()[0] for s in (HERE / "sources.sha256").read_text().splitlines()}


def labels(path, fetch):
    """The two C-order XYZ payloads are adjacent along X. Return ZYX."""
    cubes = []
    for key in CUBES:
        filename = key + "_mask.nrrd"
        raw = cached(path / filename, MASKS + key + "/" + filename,
                     HASHES[filename], 1_000_000, fetch)
        header, body = raw.split(b"\n\n", 1)
        fields = (b"sizes: 256 256 256", b"type: uint16", b"encoding: gzip",
                  b"endian: little")
        if not all(s in header for s in fields):
            raise ValueError(f"Unexpected NRRD type for {filename}")
        cubes.append(np.frombuffer(gzip.decompress(body), "<u2").reshape(256, 256, 256))
    return np.concatenate(cubes).transpose(2, 1, 0)


def _starter(plane, target):
    """Use one annotation plane. Future slices never enter the prompt."""
    xy = np.argwhere(skeletonize(plane == target))[:, ::-1]
    if len(xy) < 240:
        return None
    tree = cKDTree(xy)
    graph = tree.sparse_distance_matrix(tree, 1.42, output_type="coo_matrix").tocsr()
    _, groups = connected_components(graph)
    entry = np.flatnonzero(groups == np.bincount(groups).argmax())[0]

    def far(d):
        return np.where(np.isfinite(d), d, -1).argmax()

    first = far(dijkstra(graph, indices=entry))
    distance, predecessor = dijkstra(graph, indices=first, return_predecessors=True)
    path = [far(distance)]
    while path[-1] != first:
        path.append(predecessor[path[-1]])
    curve = gaussian_filter1d(xy[path].astype(float), 2., axis=0, mode="nearest")
    arc = np.r_[0., np.linalg.norm(np.diff(curve, axis=0), axis=1).cumsum()]
    if arc[-1] < 360:
        return None
    at = (arc[-1] - 360) / 2 + np.arange(7) * 60
    points = np.column_stack([np.interp(at, arc, x) for x in curve.T])
    x, y = np.rint(points).astype(int).T
    if (plane[y, x] != target).any() or np.linalg.norm(np.diff(points, axis=0), axis=1).min() < 35:
        return None
    return points


def paris_sites(seg):
    used = set()
    starts = {}
    for z in [*range(12, 49, 4), *range(240, 207, -4)]:
        for target in np.unique(seg[z]):
            if target == 0 or target in used:
                continue
            xy = _starter(seg[z], target)
            if xy is None:
                continue
            seed = np.column_stack([xy, np.full(7, z)]) + ORIGIN
            advance = [[0, 0, 2 if z < 128 else -2]] * 7
            key = f"paris4-{len(starts)+1:02d}"
            starts[key] = dict(seed=seed.tolist(), advance=advance, volume_url=PARIS,
                               instance=int(target))
            used.add(target)
    return starts


def native_urls(scroll):
    segment, scan, energy = SCANS[scroll]
    stem = segment[:14] + "-on-" + scan.replace("8.640um", "8.64um")
    mesh = f"{S3}{scroll}/segments/{segment}/mesh/{stem}.tifxyz"
    volume = f"{S3}{scroll}/volumes/{scan}-{energy}-masked.zarr"
    return mesh, volume


def mesh(scroll, path, fetch):
    surface, volume = native_urls(scroll)
    channels = []
    for suffix in ("x.tif", "y.tif", "z.tif", "meta.json", "0-zarray"):
        name = f"{scroll}-{suffix}"
        url = volume+"/0/.zarray" if suffix == "0-zarray" else surface+"/"+suffix
        raw = cached(path / name, url, HASHES[name], 250000, fetch)
        if suffix.endswith(".tif"):
            channels.append(tifffile.imread(BytesIO(raw)))
        elif suffix == "meta.json" and json.loads(raw)["scale"] != [.05, .05]:
            raise ValueError("Expected pitch 20")
    return np.stack(channels, axis=-1)


def windows(scroll, xyz):
    """Fixed geometric selection, independent of any CT or model result."""
    candidates = []
    for r in range(1, len(xyz)-22, 12):
        for c in range(1, xyz.shape[1]-22, 12):
            tile = xyz[r:r+23, c:c+23]
            if not np.all(np.isfinite(tile) & (tile > 0)):
                continue
            h = hashlib.sha256(f"official-01/{scroll}/{r}/{c}".encode()).digest()
            rot = h[0] % 4
            a = np.rot90(tile, rot)
            if np.linalg.norm(np.diff(a[1, 2:], axis=0), axis=-1).sum() < 360:
                continue
            if any(np.linalg.norm(np.diff(a, axis=k), axis=-1).min() < 8 for k in (0, 1)):
                continue
            if max(np.linalg.norm(a[1:, 1:] - a[:-1, :-1], axis=-1).max(),
                   np.linalg.norm(a[1:, :-1] - a[:-1, 1:], axis=-1).max()) >= 54:
                continue
            candidates.append((h, r, c, rot, tile.min((0, 1)), tile.max((0, 1))))
    taken = []
    for _, r, c, rot, lo, hi in sorted(candidates):
        if any(np.all((lo-128 <= b) & (hi+128 >= a)) for a, b in taken):
            continue
        taken.append((lo, hi))
        yield r, c, rot
        if len(taken) == 12:
            return
    raise ValueError("Fewer than 12 disjoint windows")


def starter(tile):
    """Read the seed and previous row alone, sampling by distance on the seed."""
    old, row = tile[:2, 2:].astype(float)
    arc = np.r_[0., np.linalg.norm(np.diff(row, axis=0), axis=-1).cumsum()]
    def along(a):
        return np.stack([np.interp(np.arange(7)*60, arc, y) for y in a.T], axis=1)
    return along(row), along(row-old) / 10


def grid(tile):
    """Subdivide the native bilinear patches 10x in each direction without smoothing."""
    rc = np.indices((221, 221), dtype=float) / 10
    refined = np.stack([map_coordinates(ch, rc, order=1) for ch in tile.transpose(2, 0, 1)], -1)
    return np.ascontiguousarray(refined.transpose(1, 0, 2), dtype="<f4")


def reconstruct(study, root, fetch=False):
    """Return private scoring metadata and surfaces in memory, never as prompts."""
    path = root / "sources"
    if study == "paris":
        seg = labels(path, fetch)
        return paris_sites(seg), seg
    sites, surfaces = {}, {}
    for scroll in SCANS:
        xyz = mesh(scroll, path, fetch)
        for r, c, rot in windows(scroll, xyz):
            tile = np.rot90(xyz[r:r+23, c:c+23], rot)
            seed, advance = starter(tile)
            key = scroll + "-x%05d-y%05d-z%05d" % tuple(np.rint(seed[3]).astype(int))
            sites[key] = dict(scroll=scroll, seed=seed.tolist(), advance=advance.tolist(),
                              heading=0, row=10, lo=20, hi=221, volume_url=native_urls(scroll)[1])
            surfaces[key] = grid(tile)
    return sites, surfaces


def prompt_bytes(sites):
    return encode({key: {k: site[k] for k in ("seed", "advance", "volume_url")}
                   for key, site in sites.items()})


def prepare(study, root, fetch):
    sites, _ = reconstruct(study, root, fetch)
    raw = prompt_bytes(sites)
    if digest(raw) != PINS[study]:
        raise ValueError("Starter selection differs from the frozen prompt digest. Check versions.")
    (root / "prompts.json").write_bytes(raw)
    print(f"{len(sites)} {study} prompts verified against the frozen plan")
