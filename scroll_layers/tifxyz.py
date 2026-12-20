# SPDX-License-Identifier: MIT
"""Read or publish a local VC3D TIFXYZ surface in native voxel coordinates.

Arrays are indexed [row, column, xyz]. Both the pitch argument and the on-disk
scale use (column, row) order. Scale is samples per voxel, the inverse of pitch.
Origin shifts and volume transforms belong to the caller.
"""

import json
import math
from numbers import Real
from pathlib import Path
from tempfile import TemporaryDirectory
from uuid import uuid4

import numpy as np
import tifffile


_RESERVED = {"type", "format", "uuid", "scale", "bbox", "area", "area_vx2",
             "area_cm2", "voxel_size_um"}


def _positive(value, name):
    if isinstance(value, bool) or not isinstance(value, Real):
        raise ValueError(f"{name} must be a positive number")
    try:
        value = float(value)
    except OverflowError as exc:
        raise ValueError(f"{name} is too large") from exc
    if not math.isfinite(value) or value <= 0:
        raise ValueError(f"{name} must be positive and finite")
    return value


def _pair(values, name):
    if not isinstance(values, (tuple, list, np.ndarray)) or np.shape(values) != (2,):
        raise ValueError(f"{name} must contain two numbers in column, row order")
    return [_positive(v, name) for v in values]


def _plane(path, *, mask=False):
    with tifffile.TiffFile(path) as tif:
        # The native reader uses only the first page of a stacked mask.
        if not tif.pages or (not mask and len(tif.pages) != 1):
            raise ValueError(f"Expected a single coordinate plane in {path}")
        page = tif.pages[0]
        if (len(page.shape) != 2 or min(page.shape) == 0 or page.samplesperpixel != 1
                or page.dtype.kind not in ("buif" if mask else "uif")):
            raise ValueError(f"Expected a scalar numeric TIFF in {path}")
        return page.asarray(maxworkers=1)


def read_tifxyz(directory):
    """Return absolute float32 XYZ, a boolean validity grid and the original metadata.

    Missing, negative, nonfinite or masked vertices become (-1, -1, -1).
    VC3D QuadSurface also excludes Z = 0. X and Y may be zero.
    A mask can be finer than the stored grid by integer factors along either
    axis. As in vc_reader, any zero in a vertex's pixel block excludes it.
    Legacy surface identifiers are left untouched. No UUID is required to read.
    """
    folder = Path(directory)
    meta = json.loads((folder / "meta.json").read_text(encoding="utf-8"))
    if not isinstance(meta, dict) or meta.get("format", "tifxyz") != "tifxyz":
        raise ValueError("Expected TIFXYZ metadata")
    _pair(meta.get("scale"), "scale")
    for i, axis in enumerate("xyz"):
        plane = _plane(folder / f"{axis}.tif")
        if i == 0:
            xyz = np.empty((*plane.shape, 3), dtype=np.float32)
        elif plane.shape != xyz.shape[:2]:
            raise ValueError("TIFXYZ coordinate shapes disagree")
        with np.errstate(over="ignore"):
            xyz[..., i] = plane
    ok = np.isfinite(xyz).all(axis=-1) & (xyz >= 0).all(axis=-1)
    ok &= xyz[..., 2] > 0
    mask_path = folder / "mask.tif"
    if mask_path.exists() or mask_path.is_symlink():
        mask = _plane(mask_path, mask=True)
        rows, cols = ok.shape
        height, width = mask.shape
        if height % rows or width % cols:
            raise ValueError("Mask dimensions must be integer multiples of the grid")
        pixels = np.isfinite(mask) & (mask != 0)
        ok &= pixels.reshape(rows, height // rows, cols, width // cols).all(axis=(1, 3))
    xyz[~ok] = -1
    return xyz, ok, meta


def _area(xyz, ok):
    """Sum two triangles per complete quad, sharing the top-left to bottom-right diagonal."""
    area = 0.0
    # Limit temporary cross products and float64 copies on large grids.
    step = max(1, 131072 // ok.shape[1])
    for start in range(0, len(ok) - 1, step):
        rows = slice(start, start + step + 1)
        m = ok[rows]
        valid = m[:-1, :-1] & m[:-1, 1:] & m[1:, :-1] & m[1:, 1:]
        if not valid.any():
            continue
        p = xyz[rows].astype(np.float64)
        origin = p[:-1, :-1][valid]
        diagonal = p[1:, 1:][valid] - origin
        for corners in (p[:-1, 1:], p[1:, :-1]):
            cross = np.cross(corners[valid] - origin, diagonal)
            area += float(np.linalg.norm(cross, axis=1).sum()) / 2
    return area


def _prepare(xyz, ok, pitch, voxel_um, metadata):
    raw = np.asarray(xyz)
    ok = np.asarray(ok)
    if raw.ndim != 3 or raw.shape[2] != 3 or raw.dtype.kind not in "uif":
        raise ValueError("XYZ must be a real rows × columns × 3 array")
    if ok.shape != raw.shape[:2] or ok.dtype.kind != "b" or not ok.any():
        raise ValueError("Expected a matching boolean grid with at least one valid vertex")
    scale = [1. / step for step in _pair(pitch, "pitch")]
    f32 = np.finfo(np.float32)
    if any(not float(f32.smallest_subnormal) <= s <= float(f32.max) for s in scale):
        raise ValueError("Inverse pitch falls outside the positive float32 range")
    if voxel_um is not None:
        voxel_um = _positive(voxel_um, "voxel_um")
    if metadata is None:
        metadata = {}
    if not isinstance(metadata, dict) or not all(isinstance(k, str) for k in metadata):
        raise ValueError("metadata must be a dictionary with string keys")
    conflicts = _RESERVED.intersection(metadata)
    if conflicts:
        raise ValueError(f"Reserved TIFXYZ metadata keys {sorted(conflicts)}")

    stored = np.full(raw.shape, -1, dtype="<f4")
    for i in range(3):
        values = raw[..., i][ok]
        if not np.isfinite(values).all() or values.min() < 0 or values.max() > float(f32.max):
            raise ValueError("Valid coordinates must be finite, nonnegative and fit float32")
        stored[..., i][ok] = values
    # Check after the float32 cast, which can underflow a tiny positive Z.
    if (stored[..., 2][ok] <= 0).any():
        raise ValueError("VC3D requires positive Z at every valid vertex")
    low = np.min(stored, axis=(0, 1), where=ok[..., None], initial=np.inf)
    high = np.max(stored, axis=(0, 1), where=ok[..., None], initial=-np.inf)
    area = _area(stored, ok)
    meta = dict(metadata, type="seg", format="tifxyz", uuid=str(uuid4()), scale=scale,
                bbox=[low.tolist(), high.tolist()], area_vx2=area)
    if voxel_um is not None:
        meta.update(voxel_size_um=voxel_um, area_cm2=area * voxel_um * voxel_um / 1e8)
    document = json.dumps(meta, indent=2, allow_nan=False) + "\n"
    return stored, ok, document


def _check_destination(path):
    if not path.name or path.name == "..":
        raise ValueError("Expected a new surface directory")
    if path.exists() or path.is_symlink():
        raise FileExistsError(path)


def _write_plane(path, data):
    tifffile.imwrite(path, np.ascontiguousarray(data), byteorder="<",
                     rowsperstrip=len(data), photometric="minisblack", metadata=None)
    # Check raw sentinels as well. A normalized read alone could hide corruption
    # in excluded coordinates or a missing mask file.
    actual = tifffile.memmap(path, mode="r")
    if actual.dtype != data.dtype or not np.array_equal(actual, data):
        raise OSError(f"Invalid staged TIFF {path.name}")


def write_tifxyz(directory, xyz, ok, *, pitch=(10., 20.), voxel_um=None, metadata=None):
    """Write a new, verified TIFXYZ directory and return its JSON metadata.

    Pitch is (voxels per column, voxels per row). Supply voxel_um for isotropic
    physical area in cm². Extra metadata must be JSON serializable and cannot
    override generated fields. Each new mesh gets a fresh UUID, independent of
    its directory name. Z must be positive for every valid vertex.
    Invalid input vertices are ignored. No overwrite mode.
    """
    path = Path(directory)
    _check_destination(path)
    stored, valid, document = _prepare(xyz, ok, pitch, voxel_um, metadata)
    path.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".tifxyz-", dir=path.parent) as temp:
        stage = Path(temp) / "surface"
        stage.mkdir()
        for i, axis in enumerate(("x", "y", "z", "mask")):
            data = valid.astype("u1") * 255 if axis == "mask" else stored[..., i]
            _write_plane(stage / f"{axis}.tif", data)
        (stage / "meta.json").write_text(document, encoding="utf-8")
        check, mask, meta = read_tifxyz(stage)
        if (not np.array_equal(check, stored) or not np.array_equal(mask, valid)
                or meta != json.loads(document)):
            raise OSError("TIFXYZ read-back verification failed")
        _check_destination(path)
        # A same-filesystem directory rename publishes all channels together.
        stage.rename(path)
    return meta
