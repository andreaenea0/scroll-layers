"""Preserve VC3D frame declarations. Stored XYZ = scale_factor * native XYZ."""

import math


_FIELDS = ("volume_uuid", "scale_factor")


def merge(*records):
    """Combine file, object and optional user-supplied coordinate context."""
    out = {}
    for record in records:
        if not isinstance(record, dict):
            raise ValueError("Expected VC3D metadata")
        nested = record.get("coordinates", {})
        if not isinstance(nested, dict) or set(nested).difference(_FIELDS):
            raise ValueError("Unexpected coordinate declaration")
        for group in (record, nested):
            for key in _FIELDS:
                val = group.get(key)
                if val is None:
                    continue
                if key == "volume_uuid":
                    if not isinstance(val, str) or not val.strip():
                        raise ValueError("Expected a nonempty volume ID")
                elif (type(val) not in (int, float) or not 0 < val < math.inf or
                      not math.isfinite(1./val)):
                    raise ValueError("Expected a positive finite scale factor")
                if key in out and out[key] != val:
                    raise ValueError(f"Conflicting VC3D {key}")
                out[key] = val
    return out


def native_frame(source, identifier):
    """Keep local legacy data usable, require explicit confirmation of a named frame."""
    original = merge(source)
    if original and identifier is None:
        raise ValueError("Pass --volume-id matching the CT metadata.json id")
    if original and original.get("scale_factor") is None:
        raise ValueError("Unknown scale factor. Supply native XYZ with a declared unit scale.")
    context = merge(original, {"volume_uuid": identifier, "scale_factor": 1})
    return {"coordinates": context} if identifier is not None else {}


def convert_group(record, *, volume=None, factor=None, require=False):
    """Convert one export, preserving annotations and never modifying the caller."""
    frame = merge(record, {"volume_uuid": volume, "scale_factor": factor})
    if not frame and not require:
        return record, None
    if len(frame) != 2:
        raise ValueError("Incomplete source frame. Supply volume ID and units per voxel.")
    multiplier = 1./frame["scale_factor"]
    data = {}
    for sid, item in record["points"].items():
        if not isinstance(item, dict):
            raise ValueError("Malformed VC3D point")
        coords = item.get("p")
        if (not isinstance(coords, list) or len(coords) != 3 or
                any(type(x) not in (int, float) or not 0 <= x < math.inf for x in coords)):
            raise ValueError("Expected three nonnegative XYZ coordinates")
        data[sid] = dict(item, p=[x*multiplier for x in coords])
    updated = {k: v for k, v in record.items() if k not in _FIELDS}
    updated.update(points=data, coordinates={"volume_uuid": frame["volume_uuid"], "scale_factor": 1})
    return updated, frame["volume_uuid"]
