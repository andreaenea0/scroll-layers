# SPDX-License-Identifier: MIT
"""Read one VC3D point in the frame of a level-zero volume."""
import json
import math
from pathlib import Path


def identifier(value):
    if not isinstance(value, str) or not value.strip():
        raise ValueError("A volume ID must be a nonempty string")
    return value


def scalar(value):
    if type(value) not in (int, float) or not math.isfinite(value):
        raise ValueError("Expected a finite coordinate or scale")
    return value


def declared(*documents):
    """Merge nested and historical flat declarations as in GeometryCoordinates.hpp."""
    possible = {"volume_uuid", "scale_factor"}
    result = {}
    for doc in documents:
        nested = doc.get("coordinates", {})
        if not isinstance(nested, dict) or set(nested) - possible:
            raise ValueError("Check geometry coordinate declaration")
        for source in (doc, nested):
            for key in possible:
                v = source.get(key)
                if v is None:
                    continue
                if key == "volume_uuid":
                    identifier(v)
                elif scalar(v) <= 0:
                    raise ValueError("Point scale must be positive")
                if key in result and result[key] != v:
                    raise ValueError(f"Conflicting {key} declarations")
                result[key] = v
    return result


def scan_id(scan, explicit):
    """Take a declared ID only. A matching shape or directory name is insufficient."""
    ids = set()
    if explicit is not None:
        ids.add(identifier(explicit))
    scan = Path(scan)
    if scan.is_dir():
        for name in ("meta.json", "metadata.json"):
            file = scan / name
            if not file.is_file():
                continue
            doc = json.loads(file.read_bytes())
            key = "uuid" if name == "meta.json" else "id"
            if doc.get(key) is not None:
                ids.add(identifier(doc[key]))
    if len(ids) != 1:
        raise ValueError("Supply the original --volume-id and check it against the scan metadata")
    return ids.pop()


def point_in_scan(file, scan, volume=None, scale=None):
    doc = json.loads(Path(file).read_bytes())
    if not isinstance(doc, dict) or doc.get("vc_pointcollections_json_version") != "1":
        raise ValueError("Expected VC3D point collections JSON version 1")
    rows = doc.get("collections")
    if not isinstance(rows, dict):
        raise ValueError("Missing collections")
    points = []
    for group in rows.values():
        if not isinstance(group, dict) or not isinstance(group.get("points"), dict):
            raise ValueError("Missing points")
        for entry in group["points"].values():
            if not isinstance(entry, dict):
                raise ValueError("Invalid point")
            points.append((entry.get("p"), group))
    if len(points) != 1:
        raise ValueError("Export a collection with exactly one point")
    saved, group = points[0]
    if not isinstance(saved, list) or len(saved) != 3:
        raise ValueError("A single XYZ triple is required")
    frame = declared(doc, group, {"scale_factor": scale})
    uid = scan_id(scan, volume)
    source = frame.get("volume_uuid")
    if source and source != uid:
        raise ValueError("The point and scan refer to different volumes")
    factor = frame.get("scale_factor", 1)
    native = [scalar(scalar(v) / factor) for v in saved]
    if any(v < 0 or v >= 2**31 for v in native):
        raise ValueError("Point outside native coordinate range")
    xyz = [round(v) for v in native]
    info = dict(stored_xyz=saved, scale_factor=factor, native_xyz=native,
                assumed_native_scale="scale_factor" not in frame,
                declared_volume=source, volume_uuid=uid,
                rounding_distance=math.dist(native, xyz))
    return xyz, uid, info
