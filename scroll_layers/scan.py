"""Native CT access including Blosc-Zstd level zero on the Vesuvius bucket.

The cache deliberately holds decoded blocks. Like PublicScan, it is an
application cache and is not a Zarr tree. A window digest covers the exact
decoded bytes after cropping the physical boundary.
"""
import json
from pathlib import Path
import struct

from .volume import PublicScan, _HOST, _NBYTES, _SCAN, _metadata, _request, _write


def layout(data):
    doc = json.loads(data)
    if not isinstance(doc, dict):
        raise ValueError("Expected public Zarr v2 metadata")
    codec = doc.get("compressor")
    if codec is not None:
        if (not isinstance(codec, dict)
                or set(codec) != {"id", "cname", "shuffle", "clevel", "blocksize"}
                or codec["id"] != "blosc" or codec["cname"] != "zstd"
                or type(codec["shuffle"]) is not int or codec["shuffle"] not in (0, 1, 2)
                or type(codec["clevel"]) is not int or not 0 <= codec["clevel"] <= 9
                or type(codec["blocksize"]) is not int or not 0 <= codec["blocksize"] <= _NBYTES):
            raise ValueError("Expected native uncompressed or Blosc-Zstd level 0")
    doc["compressor"] = None
    return _metadata(json.dumps(doc)), codec is not None


def decode(data):
    """Bound the v1 Blosc block by checking its fixed 16-byte header first."""
    if len(data) < 16 or len(data) > _NBYTES+16:
        raise ValueError("Invalid compressed block length")
    version, _, _, typesize, decoded, block, encoded = struct.unpack_from("<BBBBIII", data)
    if (version not in (1, 2) or typesize != 1 or decoded != _NBYTES or encoded != len(data)
            or not 1 <= block <= _NBYTES):
        raise ValueError("Incompatible Blosc block header")
    try:
        from numcodecs import blosc
    except ImportError as exc:
        raise ImportError("Install scroll-layers[zarr] to read Blosc-Zstd CT") from exc
    try:
        raw = blosc.decompress(data)
    except (ValueError, RuntimeError) as exc:
        raise ValueError("Damaged Blosc CT block") from exc
    if len(raw) != _NBYTES:
        raise ValueError("Truncated CT block")
    return raw


class NativeScan(PublicScan):
    """A PublicScan supporting two native storage layouts with no resampling."""

    def __init__(self, url, cache, *, fetch=False, workers=4):
        m = _SCAN.fullmatch(str(url))
        if m is None or ".." in m[2]:
            raise ValueError("Expected a public Vesuvius S3 volume URL")
        self.base = f"https://{_HOST}/{m[1]}/volumes/{m[2]}/0"
        self.path = Path(cache)/"volumes"/m[1]/m[2]/"0"
        self.fetch = fetch is True
        if type(workers) is not int or not 1 <= workers <= 16:
            raise ValueError("Expected 1 to 16 parallel CT requests")
        self.workers = workers
        metadata = self.path/".zarray"
        if not metadata.is_file():
            if not self.fetch:
                raise FileNotFoundError(f"Missing {metadata}. Use fetch=True to cache it.")
            data = _request(self.base+"/.zarray", 65536)
            layout(data)
            _write(metadata, data)
        if metadata.stat().st_size > 65536:
            raise ValueError("Oversized CT metadata")
        self.shape, self.compressed = layout(metadata.read_bytes())

    def _ensure(self, key):
        if not self.compressed or self._path(key).is_file() or not self.fetch:
            return super()._ensure(key)
        data = _request(self.base+"/"+"/".join(map(str, key)), _NBYTES+16, allow_empty=True)
        raw = bytes(_NBYTES) if data is None else decode(data)
        _write(self._path(key), raw)
