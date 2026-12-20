"""Read the five published surfaces locally, only after growing an X542 wall."""

import hashlib
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi
from scipy.spatial import cKDTree

from recto.winding.data import PLAN, read_xyz
from scroll_layers.volume import _request, _write

from .x542_scan import OFFSET, analysis_axes

PINS = {
    "33": [
        "409461bb4f540fd290c9c5104b0c94eb54bad5f1118a2055005d5e314ae75bf8",
        "c88e05ff4a9fb9ef89fb2f21e95a801bed1b31c3e504305811b65d26f025f4c2",
        "09d6e36e7e8223f8b90f5b7c9292bb65a03de2aefd8a7f57838f2edf201c4352",
    ],
    "34": [
        "d4aec0de16830a563023e5e2c12993582fe8fb0ad5792466a0852e8bac434e5a",
        "025caf38983af227a7a91d9c6a674dd3d313bf11f2eff9ea37d1f60a9301e343",
        "5136b8fff1b88c048fa316f56e97da6bf62b699c8997787ab7667045ed0d8676",
    ],
    "35": [
        "baefe30ad1e78067dbeacf041c0e9fad79af74d000674065a0883d6686d24bb4",
        "af34d4646739acc8a3f7ccbc868dfe3ecbabd1d20bf0ee5c9adf5b55107316c8",
        "18c96227dcb1f0b1b86cdc933ddc454846be1894352d72f44f06b302b47207b9",
    ],
    "36": [
        "9c781e467af5f1c07745fcdada643bc7a3310bff444fb6ddc8317af405e9418d",
        "40bb2d41fa419e8761f807362dea56f250dab68e1b5a50c0a2d79825346241cb",
        "66edf67b70c95005f9b4f793853bb3ab1889b77dfb1699e93ecfc0e9f1a0f64d",
    ],
    "37": [
        "3c7ae83acdea8de6b78c5d54cf420dc76653f1b0d2995516605763919309c8da",
        "ba356e0ae95e37e41d1486d17e5b6247ade2220c11026a6126e8724a5aa8be73",
        "79c189436c41bda20b4f097324865df0d85310fc37a40665a1d305abb4dc0722",
    ],
}


def read_mesh(number, frame, cache, online):
    name = str(number)
    key = PLAN["meshes"][name]["mesh"].split("-on-")[0] + "-on-20260102150214-2.399um.tifxyz/"
    for axis, expected in zip("xyz", PINS[name]):
        suffix = key + axis + ".tif"
        path = Path(cache) / suffix
        if not path.is_file():
            if not online:
                raise FileNotFoundError(path)
            data = _request(PLAN["bucket"] + suffix, 32_000_000)
            if hashlib.sha256(data).hexdigest() != expected:
                raise ValueError("Check published mesh revision")
            _write(path, data)
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(path)
    g = read_xyz(Path(cache) / key)
    return g, frame.project(g)


def pieces(number, frame, cache, online):
    g, h = read_mesh(number, frame, cache, online)
    valid = np.isfinite(g).all(-1) & (g >= 0).all(-1)
    inside = valid & (np.abs(h - (0, 0, 9940.0)) < (1800, 3250, 1650)).all(-1)
    mask = ndi.binary_dilation(inside, iterations=2) & valid
    labels, _ = ndi.label(mask, np.ones((3, 3)))
    for j, k in enumerate(ndi.find_objects(labels)):
        m = labels[k] == j + 1
        if m.sum() < 4:
            continue
        name = str(number) + ("e" if k[1].start < 500 else "")
        yield name, triangles(h[k], m)


def triangles(h, m):
    pts = []
    ok = []
    for i, j in [(0, 0), (1, 0), (0, 1), (1, 1)]:
        sl = (slice(i, i + len(h) - 1), slice(j, j + h.shape[1] - 1))
        ok.append(m[sl])
        pts.append(h[sl])
    verts = []
    for a, b, c in [(0, 1, 2), (3, 2, 1)]:
        v = ok[a] & ok[b] & ok[c]
        verts.append(np.stack([pts[k][v] for k in (a, b, c)], 1))
    return np.concatenate(verts, axis=0)


def raster(tri, axes):
    z, t, r = axes
    shape = (len(z), len(t))
    tri = tri.copy()
    tri[:, :, :2] -= [z[0], t[0]]
    tri[:, :, :2] /= [z[1] - z[0], t[1] - t[0]]
    out = np.full(np.prod(shape), np.inf)
    outer = np.full(np.prod(shape), -np.inf)
    lo = np.maximum(0, np.ceil(tri[:, :, :2].min(1)).astype(int))
    hi = np.minimum(np.array(shape) - 1, np.floor(tri[:, :, :2].max(1)).astype(int))
    dims = np.maximum(0, hi + 1 - lo)
    n = dims.prod(1)
    if n.max(initial=0) > 200000:
        raise ValueError("unusually large triangles")
    for start in range(0, len(n), 800):
        end = min(start + 800, len(n))
        nn = n[start:end]
        index = np.repeat(np.arange(start, end), nn)
        if not len(index):
            continue
        rel = np.arange(len(index)) - np.repeat(nn.cumsum() - nn, nn)
        y, x = np.divmod(rel, dims[index, 1])
        y += lo[index, 0]
        x += lo[index, 1]
        a, b, c = tri[index].transpose(1, 2, 0)
        b = b - a
        c = c - a
        det = b[0] * c[1] - c[0] * b[1]
        hit = np.abs(det) > 1.0e-9
        det = np.where(hit, det, 1.0)
        s = ((y - a[0]) * c[1] - (x - a[1]) * c[0]) / det
        v = ((x - a[1]) * b[0] - (y - a[0]) * b[1]) / det
        hit &= (s >= -1.0e-8) & (v >= -1.0e-8) & (s + v <= 1.00000001)
        radius = a[2] + s * b[2] + v * c[2]
        ids = y * shape[1] + x
        np.minimum.at(out, ids[hit], radius[hit])
        np.maximum.at(outer, ids[hit], radius[hit])
    clash = (outer - out) > 1.0e-3
    out[~np.isfinite(out) | clash] = np.nan
    return out.reshape(shape).astype(np.float32), int(clash.sum())


def dot(a, b):
    return np.sum(a * b, axis=-1)


def closest(p, tri):
    a, b, c = np.moveaxis(tri, -2, 0)
    u = b - a
    v = c - a
    w = p - a
    uu = dot(u, u)
    vv = dot(v, v)
    uv = dot(u, v)
    uw = dot(u, w)
    vw = dot(v, w)
    det = uu * vv - uv * uv
    s = (uw * vv - vw * uv) / np.maximum(det, 1.0e-14)
    t = (vw * uu - uw * uv) / np.maximum(det, 1.0e-14)
    valid = (s >= 0) & (t >= 0) & (s + t <= 1) & (det > 1.0e-14)
    q = w - s[..., None] * u - t[..., None] * v
    best = np.where(valid, dot(q, q), np.inf)
    for a0, b0 in [(a, b), (b, c), (c, a)]:
        u0 = b0 - a0
        w0 = p - a0
        alpha = np.clip(dot(u0, w0) / np.maximum(dot(u0, u0), 1e-14), 0.0, 1.0)
        delta = w0 - alpha[..., None] * u0
        best = np.minimum(best, dot(delta, delta))
    return np.sqrt(best)


def triangle_distance(q, tri):
    # bounding sphere based on known vertex distances. Use the farthest corner to keep every relevant triangle.
    centers = tri.mean(axis=1)
    extent = np.linalg.norm(tri - centers[:, None], axis=2).max(1)
    points = tri.reshape(-1, 3)
    nearest = cKDTree(points).query(q)[0]
    tree = cKDTree(centers)
    dist = np.full(len(q), np.inf)
    for j in range(0, len(q), 500):
        p = q[j : j + 500]
        cap = nearest[j : j + 500]
        groups = tree.query_ball_point(p, cap + extent.max() + 1.0e-6)
        ii = np.repeat(np.arange(len(groups)), list(map(len, groups)))
        jj = np.concatenate(groups)
        keep = np.linalg.norm(p[ii] - centers[jj], axis=1) <= cap[ii] + extent[jj] + 1.0e-6
        dd = closest(p[ii[keep]], tri[jj[keep]])
        np.minimum.at(dist, ii[keep] + j, dd)
    if np.any(dist > nearest + 1.0e-5):
        raise ValueError("miss")
    return dist


def references(frame, cache, online):
    tris = {}
    for number in [33, 34, 35, 36, 37]:
        for label, tri in pieces(number, frame, cache, online):
            if label in tris:
                raise ValueError("Unexpected branch")
            tris[label] = tri
    if set(tris) != {"33", "33e", "34", "34e", "35", "36", "37"}:
        raise ValueError("Check mesh revisions")
    # Use the same linear interpolation as in the measurement of January intensities.
    axes = analysis_axes()
    labels = {}
    for key, tri in tris.items():
        radii, clash = raster(tri, axes)
        if clash:
            raise ValueError("Overlapping rays inside one local branch")
        labels[key] = (
            ndi.affine_transform(
                radii, np.eye(2), offset=OFFSET[:2] / 5.0, output_shape=radii.shape, order=1
            )
            - OFFSET[2]
        )
    return labels, tris


def compare(points, triangles):
    if not len(points):
        return {"n": 0}
    distances = {k: triangle_distance(points + OFFSET, tri) for k, tri in triangles.items()}
    dd = np.array(list(distances.values()))
    nearest = np.array(list(distances))[np.argmin(dd, axis=0)]
    target = distances["35"]
    margin = np.min([v for k, v in distances.items() if k != "35"], axis=0) - target
    return {
        "n": len(points),
        "nearest": {k: int((nearest == k).sum()) for k in distances},
        "distance35_um": np.percentile(target, [0, 10, 50, 90, 100]).tolist(),
        "margin35_um": np.percentile(margin, [0, 10, 50, 90, 100]).tolist(),
        "lead_over_20_um": int((margin > 20).sum()),
        "lead_over_40_um": int((margin > 40).sum()),
    }
