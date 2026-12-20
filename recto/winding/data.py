"""Inputs and outputs for PHerc. 139 in the 9.362 µm reference frame."""

from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import time
import urllib.request
import uuid

import numpy as np
from numcodecs import blosc
from scipy.ndimage import map_coordinates
import tifffile

from recto.flow.volume import BUCKET, KEYS, SHAPE, TILE, decode
from .solver import inside, bracket

PLAN = json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))
if BUCKET != PLAN["bucket"] or KEYS["m7"] != PLAN["surface"] or KEYS["raw"] != PLAN["scan"]:
    raise ValueError("Unexpected public data source")
VOLUME = "20250728140407"
SCALE = [0.048780741975823265] * 2


def sha(q):
    return hashlib.sha256(q.astype("<f4").tobytes()).hexdigest()


def mesh_path(k, cache):
    return Path(cache) / PLAN["meshes"][str(k)]["mesh"]


def source_file(name, cache, online):
    path = Path(cache) / name
    if path.is_file():
        return path
    if not online:
        raise FileNotFoundError(path)
    for attempt in range(3):
        try:
            with urllib.request.urlopen(BUCKET + name, timeout=60) as resp:
                data = resp.read(4_000_001)
            if len(data) > 4_000_000:
                raise ValueError("Unexpected mesh file size")
            path.parent.mkdir(parents=True, exist_ok=True)
            partial = path.with_name(path.name + "." + uuid.uuid4().hex + ".tmp")
            partial.write_bytes(data)
            os.replace(partial, path)
            return path
        except OSError:
            if attempt == 2:
                raise
            time.sleep(2**attempt)


def read_xyz(path):
    return np.stack([tifffile.imread(Path(path) / (k + ".tif")) for k in "xyz"], -1).astype(float)


def source_mesh(k, volumes):
    info = PLAN["meshes"][str(k)]
    for name in ("meta.json", "x.tif", "y.tif", "z.tif"):
        source_file(info["mesh"] + "/" + name, volumes.cache, volumes.online)
    path = mesh_path(k, volumes.cache)
    q = read_xyz(path)
    if list(q.shape[:2]) != info["shape"] or sha(q) != info["xyz_sha256"]:
        raise ValueError("Unexpected winding " + str(k) + " coordinates in " + str(path))
    meta = json.loads((path / "meta.json").read_text(encoding="utf-8"))
    return q, meta["scale"]


def save(path, q, scale, volume=VOLUME):
    path = Path(path)
    data = q[inside(q)]
    if not len(data):
        return None
    path.mkdir()
    digest = sha(q)
    header = dict(
        uuid=str(uuid.uuid5(uuid.NAMESPACE_URL, "scroll-layers/" + digest)),
        type="seg",
        format="tifxyz",
        volume=volume,
        scale=scale,
        bbox=[data.min(0).tolist(), data.max(0).tolist()],
    )
    for k, im in zip("xyz", np.moveaxis(q, -1, 0)):
        tifffile.imwrite(
            path / (k + ".tif"),
            im.astype("<f4"),
            photometric="minisblack",
            byteorder="<",
            metadata=None,
        )
    (path / "meta.json").write_text(json.dumps(header, indent=2) + "\n", encoding="utf-8")
    return digest


def sample(volumes, source, xyz, workers=6, *, tile=None, decode_block=decode):
    n = TILE[source] if tile is None else tile
    volumes.validate(source)
    if not xyz.size:
        return np.empty(xyz.shape[:-1], dtype=np.float32)
    if (
        not np.isfinite(xyz).all()
        or np.min(xyz) < 0
        or np.any(xyz.reshape(-1, 3).max(axis=0)[::-1] >= np.array(getattr(volumes, "shape", SHAPE)) - 1)
    ):
        raise ValueError("Coordinates outside the reference volume")
    # Accumulate trilinear intensities in source-block order. Read each block once.
    blosc.set_nthreads(1)
    zyx = np.ascontiguousarray(xyz.reshape(-1, 3)[:, ::-1])
    idx = np.floor(zyx).astype(np.int32)
    pos = idx // n
    edge = ((idx + 1) // n != pos).any(1)
    key = (pos[:, 0] * 1000 + pos[:, 1]) * 1000 + pos[:, 2]
    answer = np.zeros(len(zyx), np.float32)
    inside = np.flatnonzero(~edge).astype(np.int32)
    ii = inside[np.argsort(key[inside], kind="stable")]
    regular = {
        int(key[z[0]]): z for z in np.split(ii, np.flatnonzero(np.diff(key[ii])) + 1) if z.size
    }
    e = np.flatnonzero(edge).astype(np.int32)
    b = idx[e]
    r = zyx[e] - b
    corners = np.indices((2, 2, 2)).reshape(3, -1).T
    points = (b[:, None, :] + corners[None, :, :]).reshape(-1, 3)
    weights = np.where(corners[None, :, :], r[:, None, :], 1.0 - r[:, None, :]).prod(2).ravel()
    t = points // n
    kind = (t[:, 0] * 1000 + t[:, 1]) * 1000 + t[:, 2]
    jj = np.argsort(kind, kind="stable")
    cross = {
        int(kind[z[0]]): z for z in np.split(jj, np.flatnonzero(np.diff(kind[jj])) + 1) if z.size
    }
    out = np.zeros_like(weights)

    def calc(k):
        a, b, c = k // 1000000, k // 1000 % 1000, k % 1000
        key = "/".join(map(str, (a, b, c)))
        data = volumes.read(source, key)
        z = np.zeros((n, n, n), np.uint8) if data is None else decode_block(data, n)
        origin = np.array([a * n, b * n, c * n])
        if k in regular:
            i = regular[k]
            answer[i] = map_coordinates(z, (zyx[i] - origin).T, order=1, output=np.float32)
        if k in cross:
            j = cross[k]
            out[j] = weights[j] * z[tuple((points[j] - origin).T)]

    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(calc, sorted(set(regular) | set(cross))))
    used = volumes.used.setdefault(source, set())
    for k in set(regular) | set(cross):
        used.add("%d/%d/%d" % (k // 1000000, k // 1000 % 1000, k % 1000))
    if len(e):
        answer[e] = out.reshape(-1, 8).sum(1)
    return answer.reshape(xyz.shape[:-1])


def profiles(f, volumes, source="m7"):
    """Read native steps from -6 through just beyond each ray's upper hit."""
    mask = f["ok"] & (f["span"] > 4) & (f["span"] < 80)
    P = f["Q"][mask].astype(float)
    D = f["N"][mask].astype(float)
    T = f["span"][mask].astype(float)
    height = np.arange(-6.0, 86.0)
    y, x = np.where(height[None, :] < (T[:, None] + 6.5))
    pos = P[y] + D[y] * height[x, None]
    V = np.zeros((len(T), len(height)), np.float32)
    V[y, x] = sample(volumes, source, pos)
    # Keep compact working profiles. Filtering is performed in float32.
    return mask, V.astype(np.float16).astype(np.float32)


def measure(lo, hi, volumes):
    if lo >= hi:
        raise ValueError("Specify the inner winding first")
    A, scale = source_mesh(lo, volumes)
    B, _ = source_mesh(hi, volumes)
    f = bracket(A, B)
    f["active"], f["signal"] = profiles(f, volumes)
    return f, scale
