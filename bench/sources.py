"""Pinned inputs for seven-point tracing. Only fetch=True permits network I/O.

Use protocol(cache, fetch=True) to obtain the two evaluation documents. Pass
any subset of starts_doc["starts"] to prepare(cache, starts, fetch=True) to
materialize its raw pitch-2 grids. Give the tracer prompts(starts) only.
Keep the cache outside the repository. No volume data is downloaded here.

Source code and input data have separate licenses. ATLAS-15k lists MIT.
CanadaApollo6's evaluation repository lists CC BY-NC 4.0. Consult the scan
terms at https://scrollprize.org/data#licenses before sharing derivatives.
https://huggingface.co/datasets/Qualzz20/ATLAS-15k
https://huggingface.co/CanadaApollo6/sheet-tracer-ct-accept
"""

import hashlib
import json
import os
import re
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.request import urlopen

import numpy as np


ATLAS_REVISION = "fabd0c5496d5584a5f4c5783ee60d471198e182f"
PROTOCOL_REVISION = "36262f70820155b196e5c2cd3468923011e34201"
_ATLAS = f"https://huggingface.co/datasets/Qualzz20/ATLAS-15k/resolve/{ATLAS_REVISION}/"
_EVAL = f"https://huggingface.co/CanadaApollo6/sheet-tracer-ct-accept/resolve/{PROTOCOL_REVISION}/eval/"
_S3 = "https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/"
_START = re.compile(r"(PHerc[A-Za-z0-9]{1,24})-x[0-9]{1,9}-y[0-9]{1,9}-z[0-9]{1,9}")
_GRID_LIMIT = 2_200_000


@dataclass(frozen=True)
class _File:
    name: str
    url: str
    size: int
    sha256: str


_DOCUMENTS = (
    _File("starts.json", _EVAL + "starts.json", 987206,
          "5ac00f39182f644804de366b96b86a1f362494d030dccb5899e82269e88338f4"),
    _File("scores1.json", _EVAL + "scores1.json", 1340960,
          "d3f6c4a7c00fb64618ce321648a4f075aea103d4d5ee9bc95203bf52db4ef991"),
)
# Size and Git LFS SHA-256 in ATLAS shard order at ATLAS_REVISION.
_PINS = (
    (475572140, "d2e37059ef9475cf6b0bc2a9780b49390f13d164ae7eb2f0c1d84a1537443e1a"),
    (480127540, "dd5e8b2cb63f99b6762bdc0cdf521b4db3377eeaa1bfe57d1fb34da1acfc07d6"),
    (479681187, "d6013381748c4610206a8c21ae4a043d9823aa05f2087782cf2542452e52e389"),
    (487892540, "d67b990ec932ff525f5c74316dcb39f40bd65260e4a30ffaf5c1496f43fdba6e"),
    (471841374, "a51f7e395492f000e85274898f1c7143596d395f29a984cf39ff96f0a376daa2"),
    (481471708, "c7abd9680ab771ac0abfbabec5e60b120525592da703e3d9b856d1d82404f87c"),
    (475234784, "cacf6215db185110d69934f36392402c7be37833e151ddb092f40b5e7241e8f3"),
    (497070022, "26417073245f3ee77a45b297ddc8d1c72ccb8a35426ebbcf2ecd538050c0c424"),
    (499325328, "76b76137416ebfa4264e24e5c81c23750d9c7fd271b005409c40e8ec15411c7d"),
    (470727939, "3d09ff36d8f1de45a31ec9b49b18fe84522a8c7d202146a06287fef99322e04e"),
    (470569832, "cf1eba59098a7e284d1d4b7e3355472f6fffcaaa7da9e2a5ea3c4bdfb82af27b"),
    (468567556, "ab1125335fc5147c4d9f5841c27dd5b32cf546a88a7555102bf1e63b73f3c17c"),
    (463985437, "e3bcf7f5e59c148657ab4b38a0ee3ab47b15e23007241ce732707a4f8f61a431"),
    (473044831, "a20510a202052d5553ea6d3fe62a8b8749777c4a6b53018c1549760c420e39e3"),
    (471240138, "2682435025c41643331d1721961883e391541ec9a0a95d2e3f1055fa4cf9ad02"),
    (481454928, "f0c4b976d20acf265b57f2c8114033a803626db8fa3c21f9d92d604618ca948e"),
    (490919385, "f555a451451f85363354c8f5aad81ce928b4acaeceaa3cc893151ece994214e0"),
    (469458537, "6ba0521cadf72524c5c6c5fd47c1697ee87aa4ef50e2c9a2a1d9cd2c9401e241"),
)
_SHARDS = {}
for _i, (_size, _sha) in enumerate(_PINS):
    _filename = f"train-{_i:05d}-of-00018.parquet"
    _SHARDS["data/" + _filename] = _File(_filename, _ATLAS + "data/" + _filename, _size, _sha)


def _cache(cache):
    root = Path(cache)
    if root.is_symlink() or (root.exists() and not root.is_dir()):
        raise ValueError("Expected a cache directory, not a file or symlink")
    return root


def _regular(path):
    if path.is_symlink() or (path.exists() and not path.is_file()):
        raise ValueError(f"Refusing a non-regular cache entry at {path}")
    return path


@contextmanager
def _output(path):
    """Publish only complete, validated files, including on interrupted fetches."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=path.parent, prefix=".partial-", delete=False) as buf:
        temp = Path(buf.name)
        try:
            yield buf
            buf.close()
            os.replace(temp, _regular(path))
        finally:
            buf.close()
            temp.unlink(missing_ok=True)


def _check_stream(source, spec, dest=None):
    digest = hashlib.sha256()
    remaining = spec.size
    while remaining:
        block = source.read(min(1024**2, remaining))
        if not block:
            raise ValueError(f"Truncated {spec.name}")
        digest.update(block)
        remaining -= len(block)
        if dest is not None:
            dest.write(block)
    if source.read(1) or digest.hexdigest() != spec.sha256:
        raise ValueError(f"Size or SHA-256 mismatch for {spec.name}")


def _obtain(cache, spec, fetch):
    path = _regular(_cache(cache) / spec.name)
    if path.exists():
        with path.open("rb") as src:
            _check_stream(src, spec)
    elif fetch is True:
        # All URLs here come from the release constants, never a site record.
        with urlopen(spec.url, timeout=90) as response:
            if response.status != 200 or not response.geturl().startswith("https://"):
                raise OSError(f"Unexpected response for {spec.name}")
            with _output(path) as output:
                _check_stream(response, spec, output)
    else:
        raise FileNotFoundError(f"Missing {path}. Pass fetch=True to obtain the pinned file.")
    return path


def protocol(cache, *, fetch=False):
    """Verify both pinned files and return (starts_doc, scores_doc)."""
    starts, scores = [json.loads(_obtain(cache, spec, fetch).read_bytes())
                      for spec in _DOCUMENTS]
    if (starts["atlas_commit"] != ATLAS_REVISION or starts["atlas_repo"] != "Qualzz20/ATLAS-15k"
            or len(starts["starts"]) != 439 or starts["starts"].keys() != scores["results"].keys()
            or set(starts["train_scrolls"]) & set(starts["test_scrolls"])):
        raise ValueError("Unexpected evaluation manifest")
    return starts, scores


def _scroll(key):
    matched = _START.fullmatch(key) if isinstance(key, str) else None
    if not matched:
        raise ValueError("Invalid ATLAS patch identifier")
    return matched[1]


def _volume(value, scroll):
    prefix = _S3 + scroll + "/volumes/"
    if (not isinstance(value, str) or not value.startswith(prefix)
            or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]{1,200}\.zarr", value[len(prefix):])):
        raise ValueError("Unrecognised native CT volume")
    return value


def _prompt(key, site):
    scroll = _scroll(key)
    if site.get("scroll", scroll) != scroll:
        raise ValueError("Scroll and patch identifier disagree")
    volume = _volume(site["volume_url"], scroll)
    seed, advance = (np.asarray(site[k], dtype=float) for k in ("seed", "advance"))
    if (seed.shape != (7, 3) or advance.shape != (7, 3)
            or not np.isfinite(seed).all() or not np.isfinite(advance).all()
            or (seed < 0).any() or (np.abs(advance).max(axis=1) == 0).any()):
        raise ValueError(f"Invalid prompt for {key}")
    return dict(seed=seed.tolist(), advance=advance.tolist(), volume_url=volume)


def prompts(starts):
    """Detach all inference inputs, excluding future geometry and metadata."""
    return {key: _prompt(key, site) for key, site in starts.items()}


def _location(cache, key):
    _scroll(key)
    folder = _cache(_cache(cache) / "reference")
    return _regular(folder / (key + ".npy"))


def _grid_hash(grid):
    return hashlib.sha256(memoryview(grid).cast("B")).hexdigest()


def _check_grid(grid, site):
    if (grid.ndim != 3 or grid.shape[2] != 3 or min(grid.shape[:2]) < 2
            or grid.dtype != "<f4" or not grid.flags.c_contiguous
            or grid.nbytes > _GRID_LIMIT or _grid_hash(grid) != site["grid_sha256"]):
        raise ValueError("Unexpected ATLAS geometry or grid SHA-256 mismatch")


def reference(cache, key, site):
    """Read the unrotated float32 XYZ grid, validating its raw payload each time."""
    path = _location(cache, key)
    with path.open("rb") as stream:
        if np.lib.format.read_magic(stream) != (1, 0):
            raise ValueError("Expected a NumPy v1 grid generated by prepare()")
        shape, fortran, dtype = np.lib.format.read_array_header_1_0(stream)
        if (len(shape) != 3 or shape[2] != 3 or min(shape) < 1
                or fortran or dtype != "<f4" or shape[0] * shape[1] * 12 > _GRID_LIMIT):
            raise ValueError("Invalid grid header")
        raw = stream.read(shape[0] * shape[1] * 12 + 1)
    grid = np.frombuffer(raw, dtype="<f4").reshape(shape).copy()
    _check_grid(grid, site)
    return grid


def _parquet():
    try:
        import pyarrow.parquet as pq
    except ImportError as exc:
        raise ImportError("Materializing ATLAS references requires pyarrow") from exc
    return pq


def _row_grid(batch, row):
    channels = []
    for channel in "xyz":
        rows = batch.column(batch.schema.get_field_index(channel))[row].values
        lengths = rows.value_lengths().to_numpy()
        if (len(rows) < 2 or rows.null_count or not np.all(lengths == lengths[0])
                or not 2 <= lengths[0] <= _GRID_LIMIT // (len(rows) * 12)):
            raise ValueError("Invalid ATLAS channel dimensions")
        values = rows.flatten()
        if values.null_count:
            raise ValueError("Missing ATLAS channel value")
        channels.append(values.to_numpy().reshape(len(rows), -1))
    return np.ascontiguousarray(np.stack(channels, axis=2), dtype="<f4")


def _patches(path, requested):
    """Yield the requested row indices in shard order with bounded batch memory."""
    pending = dict(requested)
    if not pending:
        return
    columns = ["id", "scroll", "scan", "x", "y", "z"]
    with _parquet().ParquetFile(path) as reader:
        begin = 0
        for batch in reader.iter_batches(columns=columns, batch_size=24):
            end = begin + len(batch)
            for position in sorted(k for k in pending if begin <= k < end):
                row = position - begin
                key = pending.pop(position)
                identifier, scroll, scan = [
                    batch.column(batch.schema.get_field_index(k))[row].as_py()
                    for k in columns[:3]
                ]
                if key != identifier or scroll != _scroll(key) or not scan.endswith("/0"):
                    raise ValueError(f"{path.name} row {position} does not match {key}")
                volume = scan[:-2].replace(".s3.amazonaws.com/", ".s3.us-east-1.amazonaws.com/")
                yield position, key, _volume(volume, scroll), _row_grid(batch, row)
            if not pending:
                return
            begin = end
    raise ValueError(f"Missing requested row in {path.name}")


def _reconstruct(grid, site):
    """Recover seven positions by arc length and directions by node index."""
    h, r, a, b = [site[k] for k in ("heading", "row", "lo", "hi")]
    if any(type(x) is not int for x in (h, r, a, b)) or h not in range(4):
        raise ValueError("Invalid grid orientation or seed coordinates")
    oriented = np.rot90(grid, h).swapaxes(0, 1)
    if not (1 <= r < len(oriented) and 0 <= a < b - 1 < oriented.shape[1]):
        raise ValueError("Starter lies outside the ATLAS patch")
    previous, row = oriented[r-1:r+1, a:b].astype(float)
    distances = np.linalg.norm(np.diff(row, axis=0), axis=1)
    knots = np.r_[0., distances.cumsum()]
    if not knots[-2] < 360 <= knots[-1]:
        raise ValueError("Starter does not end at the 360-voxel crossing")
    seed = np.column_stack([np.interp(np.arange(7) * 60, knots, x) for x in row.T])
    samples = np.linspace(0, len(row)-1, 7)
    advance = np.column_stack([np.interp(samples, np.arange(len(row)), x)
                               for x in (row-previous).T])
    return seed, advance


def _check_prompt(grid, site):
    positions, vectors = _reconstruct(grid, site)
    if (not np.allclose(positions, site["seed"], rtol=0, atol=1e-6)
            or not np.allclose(vectors, site["advance"], rtol=0, atol=.002)):
        raise ValueError("ATLAS geometry does not reproduce the recorded prompt")


def _store(cache, key, site, grid):
    _check_grid(grid, site)
    _check_prompt(grid, site)
    path = _location(cache, key)
    if path.exists():
        reference(cache, key, site)
    else:
        with _output(path) as stream:
            np.save(stream, grid, allow_pickle=False)


def prepare(cache, starts, *, fetch=False):
    """Build verified reference/<id>.npy files for a full or partial manifest.

    Already valid references need neither PyArrow nor their source shards.
    Invalid cache entries raise an error instead of being silently replaced.
    """
    needed = {}
    for key, site in starts.items():
        _prompt(key, site)
        shard, row = site["atlas_parquet"], site["atlas_row"]
        if shard not in _SHARDS or type(row) is not int or row < 0:
            raise ValueError(f"Invalid ATLAS shard or row for {key}")
        if not re.fullmatch(r"[a-f0-9]{64}", site["grid_sha256"]):
            raise ValueError("Invalid reference digest")
        if _location(cache, key).exists():
            _check_prompt(reference(cache, key, site), site)
        else:
            positions = needed.setdefault(shard, {})
            if row in positions:
                raise ValueError("Duplicate ATLAS row in manifest")
            positions[row] = key
    for shard, targets in sorted(needed.items()):
        if fetch is True:
            _parquet()  # Check the optional dependency before a large download.
        path = _obtain(cache, _SHARDS[shard], fetch)
        for _, key, volume, grid in _patches(path, targets):
            site = starts[key]
            if site["volume_url"] != volume:
                raise ValueError(f"ATLAS volume mismatch for {key}")
            _store(cache, key, site, grid)
