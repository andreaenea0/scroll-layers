"""Read small, oriented windows of a native XYZ prompt from ZYX tomography."""

from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path
import re
from tempfile import NamedTemporaryFile
import time
from urllib.error import HTTPError, URLError
from urllib.parse import urlsplit
from urllib.request import HTTPRedirectHandler, Request, build_opener
from xml.etree import ElementTree

import numpy as np

from ._geometry import blur, orthogonal, unit


_CHUNK = 128
_NBYTES = _CHUNK**3
_HOST = "vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com"
_SCAN = re.compile(
    r"https://vesuvius-challenge-open-data\.s3(?:\.us-east-1)?\.amazonaws\.com/"
    r"(PHerc[A-Za-z0-9]+)/volumes/([0-9]+-[A-Za-z0-9._-]+\.zarr)(?:/0)?/?"
)


@dataclass(frozen=True)
class Window:
    """Image in ZYX order, XYZ origin, cache keys and a reproducibility digest."""
    image: np.ndarray
    origin: np.ndarray
    blocks: tuple
    sha256: str


def _check_shape(shape):
    size = np.asarray(shape)
    if size.shape != (3,) or size.dtype.kind not in "iu" or (size < 2).any():
        raise ValueError("Invalid 3-D volume shape")
    return size.astype(np.int64)


def blocks_for(seed, advance, shape):
    """Plan a conservative set of 128-cubed chunks, using the prompt alone.

    This sampling box has 24 extra voxels on each edge, and extends by
    86 voxels on each side along the local sheet normal. Outside those
    blocks the local window is filled with zeros. Large folds leaving the
    box cannot be recovered in this mode.
    """
    shape = _check_shape(shape)
    from .trace import validate

    p, v = validate(seed, advance)
    if (p > shape[::-1]-1).any():
        raise ValueError("Prompt outside the scan")
    t = unit(np.gradient(p, axis=0))
    a = orthogonal(blur(unit(v), 1.), t)
    n = unit(np.cross(a, t))
    x = np.arange(-24., 384.1, 12.)/60.
    i = np.floor(x).astype(int).clip(0, 5)
    f = (x-i)[:, None]

    def interpolate(q):
        return (1.-f)*q[i]+f*q[i+1]

    positions = interpolate(p)
    forward = unit(interpolate(a))
    normals = unit(interpolate(n))
    line = positions[:, None]+forward[:, None]*np.linspace(-24., 264., 17)[None, :, None]
    depth = np.linspace(-86., 86., 9)[None, None, :, None]
    points = (line[:, :, None]+normals[:, None, None]*depth).reshape(-1, 3)
    keys = np.unique(np.floor(points[:, ::-1]/_CHUNK).astype(np.int64), axis=0)
    inside = ((keys >= 0) & (keys*_CHUNK < shape)).all(1)
    return tuple(tuple(map(int, key)) for key in keys[inside])


def _slices(key, shape):
    start = np.asarray(key)*_CHUNK
    return tuple(slice(int(a), int(b)) for a, b in zip(start, np.minimum(shape, start+_CHUNK)))


def _assemble(shape, blocks, reader):
    # All edge chunks are clipped to the actual volume bounds.
    size = _check_shape(shape)
    if not blocks:
        raise ValueError("Empty window")
    lower = np.min(blocks, axis=0)*_CHUNK
    upper = np.minimum(size, (np.max(blocks, axis=0)+1)*_CHUNK)
    if np.prod(upper-lower, dtype=object) > 2**31:
        raise ValueError("Local window exceeds 2 GiB. Check the prompt and orientation.")
    image = np.zeros(upper-lower, dtype=np.uint8)
    digest = hashlib.sha256()
    for key in blocks:
        src = _slices(key, size)
        dst = tuple(slice(s.start-i, s.stop-i) for s, i in zip(src, lower))
        block = np.asarray(reader(key, src))
        if block.dtype != np.uint8 or block.shape != image[dst].shape:
            raise ValueError(f"Invalid CT block at {key}")
        image[dst] = block
        digest.update(np.asarray(key, dtype="<i8").tobytes())
        digest.update(np.ascontiguousarray(block))
    return Window(image, lower[::-1].copy(), blocks, digest.hexdigest())


def window(array, seed, advance):
    """Read from an open ZYX uint8 Zarr, NumPy array or compatible store."""
    if np.dtype(array.dtype) != np.uint8:
        raise ValueError("Native uint8 intensity expected")
    blocks = blocks_for(seed, advance, array.shape)
    return _assemble(array.shape, blocks, lambda key, slices: array[slices])


def local_array(path):
    """Open .npy without pickle, or a Zarr array/group with native level 0."""
    path = Path(path)
    if path.suffix.lower() == ".npy":
        return np.load(path, mmap_mode="r", allow_pickle=False)
    if not path.is_dir():
        raise ValueError("Expected a .npy file or a local OME-Zarr directory")
    try:
        import zarr
    except ImportError as exc:
        raise ImportError("Install scroll-layers[zarr] to open local Zarr stores") from exc
    store = zarr.open(str(path), mode="r")
    return store if hasattr(store, "shape") else store["0"]


class _NoRedirect(HTTPRedirectHandler):
    def redirect_request(self, *args, **kwargs):
        raise ValueError("Unexpected redirect from public volume store")


def _missing_key(body, url):
    """Distinguish a missing Zarr chunk from a proxy error or missing bucket."""
    if len(body) > 16384 or b"<!DOCTYPE" in body.upper():
        return False
    try:
        root = ElementTree.fromstring(body)
    except (ElementTree.ParseError, ValueError):
        return False
    return (root.tag == "Error" and root.findtext("Code") == "NoSuchKey"
            and root.findtext("Key") == urlsplit(url).path.lstrip("/"))


def _request(url, limit, *, allow_empty=False):
    """Bounded, anonymous GET to the single region-specific public origin."""
    request = Request(url, headers={"User-Agent": "scroll-layers/0.1"})
    for attempt in range(4):
        try:
            with build_opener(_NoRedirect).open(request, timeout=30) as response:
                data = response.read(limit+1)
                if response.status != 200 or len(data) > limit:
                    raise ValueError("Unexpected public CT response")
                return data
        except HTTPError as exc:
            if exc.code == 404:
                with exc:
                    missing = _missing_key(exc.read(16385), url)
                if missing:
                    if allow_empty:
                        return None
                    raise
            if exc.code not in (404, 408, 429, 500, 502, 503, 504) or attempt == 3:
                raise
        except (URLError, TimeoutError, ConnectionError):
            if attempt == 3:
                raise
        time.sleep(2**attempt)
    raise RuntimeError("CT service did not respond")


def _write(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=path.parent, delete=False) as out:
        out.write(data)
        tmp = Path(out.name)
    tmp.replace(path)


def _metadata(data):
    doc = json.loads(data)
    if not (doc.get("zarr_format") == 2 and doc["chunks"] == [_CHUNK]*3
            and doc["dtype"] == "|u1" and doc["order"] == "C" and doc["fill_value"] == 0
            and doc.get("compressor") is None and not doc.get("filters")
            and doc.get("dimension_separator") == "/"):
        raise ValueError("Use a local Zarr reader for this storage layout")
    return tuple(map(int, _check_shape(doc["shape"])))


class PublicScan:
    """Native uncompressed Vesuvius S3 volume. Network access is opt-in.

    Caches are keyed by both scroll and acquisition. Only an S3 NoSuchKey reply naming the requested key represents
    fill, after checking the exact Zarr metadata.
    Every other network error propagates, including access denied.
    """

    def __init__(self, url, cache, *, fetch=False, workers=4):
        m = _SCAN.fullmatch(str(url))
        if m is None or ".." in m[2]:
            raise ValueError("Expected a public Vesuvius S3 volume URL")
        self.base = f"https://{_HOST}/{m[1]}/volumes/{m[2]}/0"
        self.path = Path(cache)/"volumes"/m[1]/m[2]/"0"
        self.fetch = fetch is True
        if not isinstance(workers, int) or not 1 <= workers <= 16:
            raise ValueError("Expected 1 to 16 parallel CT requests")
        self.workers = workers
        metadata = self.path/".zarray"
        if not metadata.is_file():
            if not self.fetch:
                raise FileNotFoundError(f"Missing {metadata}. Use fetch=True to cache it.")
            data = _request(self.base+"/.zarray", 65536)
            _metadata(data)
            _write(metadata, data)
        self.shape = _metadata(metadata.read_bytes())

    def _path(self, key):
        return self.path/".".join(map(str, key))

    def _ensure(self, key):
        dest = self._path(key)
        if dest.is_file():
            if dest.stat().st_size != _NBYTES:
                raise ValueError(f"Truncated CT block at {dest}")
            return
        if not self.fetch:
            raise FileNotFoundError(f"Missing {dest}. Use fetch=True to cache it.")
        data = _request(self.base+"/"+"/".join(map(str, key)), _NBYTES, allow_empty=True)
        if data is None:
            data = bytes(_NBYTES)
        if len(data) != _NBYTES:
            raise ValueError(f"Incomplete public CT block at {key}")
        _write(dest, data)

    def _read(self, key, src):
        data = np.fromfile(self._path(key), dtype=np.uint8).reshape((_CHUNK,)*3)
        return data[tuple(slice(0, s.stop-s.start) for s in src)]

    def window(self, seed, advance):
        keys = blocks_for(seed, advance, self.shape)
        if self.fetch and self.workers > 1:
            with ThreadPoolExecutor(max_workers=self.workers) as pool:
                list(pool.map(self._ensure, keys))
        else:
            for key in keys:
                self._ensure(key)
        return _assemble(self.shape, keys, self._read)
