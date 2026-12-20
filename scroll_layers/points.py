"""Convert ordered VC3D v1 point collections to native guides.

Only XYZ, edition order and the user-selected collection IDs are needed.
No component of the input JSON is interpreted as a path or a command.
"""

import json
from pathlib import Path
import re
import uuid

import numpy as np

from .span import Guides
from .frames import convert_group, merge, native_frame


def _unique(items):
    values = {}
    for key, value in items:
        if key in values:
            raise ValueError(f"Duplicate JSON key {key!r}")
        values[key] = value
    return values


def _identifier(key):
    if (not isinstance(key, str) or not re.fullmatch(r"0|[1-9][0-9]{0,19}", key)
            or int(key) >= 2**64):
        raise ValueError("Expected a decimal VC3D identifier")
    return int(key)


def read_collections(path):
    """Read version 1. Return a mapping from numeric IDs to collection records."""
    raw = json.loads(Path(path).read_bytes(), object_pairs_hook=_unique)
    if not isinstance(raw, dict) or raw.get("vc_pointcollections_json_version") != "1":
        raise ValueError("Expected VC3D point collections JSON version 1")
    entries = raw.get("collections")
    if not isinstance(entries, dict):
        raise ValueError("Expected a collections object")
    collections = {}
    for name, row in entries.items():
        key = _identifier(name)
        if (not isinstance(row, dict) or not isinstance(row.get("points"), dict)
                or not isinstance(row.get("name"), str)):
            raise ValueError(f"Malformed collection {key}")
        frame = merge(raw, row)
        if frame or "coordinates" in row or "coordinates" in raw:
            row = dict(row, coordinates=frame)
        collections[key] = row
    return collections


def _ordered(collection):
    rows = []
    for key, record in collection["points"].items():
        if not isinstance(record, dict):
            raise ValueError("Expected a point object")
        order = record.get("creation_time", 0)
        if type(order) is not int or not -(2**63) <= order < 2**63:
            raise ValueError("creation_time must be an integer")
        p = record.get("p")
        if (not isinstance(p, list) or len(p) != 3 or
                any(type(x) not in (int, float) or not 0 <= x <= 2**30 for x in p)):
            raise ValueError("Each p must have three finite nonnegative native XYZ coordinates")
        rows.append((order, _identifier(key), p))
    if len(rows) < 2:
        raise ValueError("At least two points per trace are required")
    # Match the ordering used by VC3D's PointsOverlayController.
    return np.array([r[2] for r in sorted(rows)], dtype=float)


def _arc(p):
    step = np.linalg.norm(np.diff(p, axis=0), axis=-1)
    if step.min() < 1.e-4 or step.max() > 102.:
        raise ValueError("Repeated or widely spaced clicks. Check trace order and gaps over 102 voxels.")
    return np.r_[0., step.cumsum()]


def convert(collections, ids, rows, *, reverse=(), stride=3, cols=None, resample=None, lattice=False):
    """Use matched clicks, or opt in to interpolation at equal fractional arc.

    resample is the desired width in cells. Endpoints must correspond across
    traces. Neither mode estimates correspondence or checks sheet identity.
    """
    ids, reverse = list(ids), list(reverse)
    if (len(ids) < 2 or len(set(ids)) != len(ids) or len(ids) != len(rows)
            or any(type(i) is not int or i not in collections for i in ids)):
        raise ValueError("Select distinct collection IDs, one per output row index")
    if len(set(reverse)) != len(reverse) or any(type(i) is not int or i not in ids for i in reverse):
        raise ValueError("List selected IDs to reverse at most once")
    allowed = range(3, 13) if lattice else range(1, 4)
    if type(stride) is not int or stride not in allowed:
        raise ValueError("Use stride 3 to 12 for a lattice, 1 to 3 for curves")
    if lattice and resample is not None:
        raise ValueError("A lattice requires matched landmarks in both directions")
    if cols is not None and resample is not None:
        raise ValueError("Choose exact columns or resampling")
    traces = []
    volumes = set()
    for i in ids:
        obj, volume = convert_group(collections[i], require="coordinates" in collections[i])
        volumes.add(volume)
        if len(volumes) > 1:
            raise ValueError("Confirm one volume and scale for every selected trace")
        p = _ordered(obj)
        traces.append(p[::-1] if i in reverse else p)
    aligned = []
    for i, p in enumerate(traces):
        if not lattice:
            arc = _arc(p)
        if i:
            prev = traces[i-1][[0, -1]]
            ends = p[[0, -1]]
            if np.linalg.norm(prev-ends[::-1]) < np.linalg.norm(prev-ends):
                raise ValueError(f"Endpoint order disagrees at collection {ids[i]}. Check --reverse.")
        if resample is None:
            if len(p) != len(traces[0]):
                raise ValueError("Provide matching clicks per curve or request --resample")
            if cols is None:
                cols = np.arange(len(p))*stride
            aligned.append(p)
        else:
            if type(resample) is not int or not 6 <= resample <= 2048:
                raise ValueError("Resample to 6 through 2048 cells")
            if not 14.*resample <= arc[-1] <= 26.*resample:
                raise ValueError("Trace length inconsistent with requested width at 20 voxels per cell")
            cols = np.r_[np.arange(0, resample, stride), resample]
            s = (cols/resample)*arc[-1]
            aligned.append(np.stack([np.interp(s, arc, x) for x in p.T], axis=1))
    if lattice:
        from .lattice import Lattice
        return Lattice(rows, cols, np.stack(aligned))
    return Guides(rows, cols, np.stack(aligned))


def to_collections(guides):
    """Make a *new* VC3D v1 document with one collection per guide row.

    The output has new IDs and no links to a store. Loading collections can
    replace existing annotations in VC3D. Use an isolated copy for inspection.
    """
    result = {}
    pid = 1
    for i, (row, line) in enumerate(zip(guides.rows, guides.xyz, strict=True), start=1):
        points = {}
        for point in line:
            points[str(pid)] = {"p": point.tolist(), "creation_time": 0, "wind_a": None}
            pid += 1
        result[str(i)] = dict(uuid=str(uuid.uuid4()), name=f"Guide row {row}",
                              points=points, metadata={"winding_is_absolute": False},
                              color=[0.1, 0.75, 0.95])
    return {"vc_pointcollections_json_version": "1", "collections": result}


def _output(path, record):
    if not path:
        raise ValueError("Supply --out for a new file")
    data = json.dumps(record, allow_nan=False, indent=2)+"\n"
    with path.open("x", encoding="utf-8") as file:
        file.write(data)


def _convert(args):
    if args.exports:
        if args.list or args.ids:
            raise ValueError("Select exports in row order without --ids or --list")
        groups = {}
        for i, path in enumerate(args.exports, 1):
            row = read_collections(path)
            if len(row) != 1:
                raise ValueError("Provide one collection per export")
            groups[i] = next(iter(row.values()))
        args.ids = list(groups)
    else:
        groups = read_collections(args.file)
    if args.list:
        if args.out or args.ids or args.rows or args.reverse or args.cols or args.resample is not None:
            raise ValueError("Use --list on its own with --file")
        print(json.dumps([{"id": k, "name": rec["name"], "count": len(rec["points"])}
                          for k, rec in sorted(groups.items())], indent=2))
        return 0
    if not args.ids or not args.rows:
        raise ValueError("Specify --ids and corresponding --rows")
    step = args.stride if args.stride is not None else (12 if args.lattice else 3)
    normalized, volumes = {}, set()
    for i in args.ids:
        if i not in groups:
            raise ValueError(f"No collection {i}")
        row, volume = convert_group(groups[i], volume=args.volume_id, factor=args.units_per_voxel,
                                    require=args.exports is not None or "coordinates" in groups[i])
        volumes.add(volume)
        normalized[i] = row
    if len(volumes) != 1:
        raise ValueError("All exports must use the same confirmed volume")
    g = convert(normalized, args.ids, args.rows, reverse=args.reverse, stride=step, lattice=args.lattice,
                cols=args.cols, resample=args.resample)
    _output(args.out, dict(g.record(), **native_frame({}, volumes.pop())))
    print(json.dumps({"guides_sha256": g.digest(), "shape": g.shape,
                      "anchors": g.xyz.size//3, "resampled": args.resample is not None}))
    return 0


def _export(args):
    if args.lattice:
        from .lattice import Lattice
        g = Lattice.read(args.anchors)
    else:
        g = Guides.read(args.anchors)
    doc = json.loads(args.anchors.read_bytes(), object_pairs_hook=_unique)
    frame = merge(doc)
    _output(args.out, dict(to_collections(g), **native_frame(doc, frame.get("volume_uuid"))))
    print(json.dumps({"guides_sha256": g.digest(), "rows": g.rows.tolist(),
                      "cols": g.cols.tolist(), "ids": list(range(1, len(g.rows)+1)),
                      "warning": "Open in a copy. VC3D may replace existing collections."}))
    return 0


def add_points(subs):
    job = subs.add_parser("points", help="read ordered traces from a VC3D v1 point collections file")
    src = job.add_mutually_exclusive_group(required=True)
    src.add_argument("--file", type=Path, help="VC3D v1 file with one or more collections")
    src.add_argument("--exports", type=Path, nargs="+", help="one VC3D object export per row in order")
    job.add_argument("--volume-id", help="explicit metadata.json id shared by the selected exports")
    job.add_argument("--units-per-voxel", type=float, help="confirm stored scale of all selected exports")
    job.add_argument("--list", action="store_true", help="list collection IDs, names and counts only")
    job.add_argument("--ids", nargs="+", type=int, help="numeric collection IDs in row order")
    job.add_argument("--rows", nargs="+", type=int, help="matching row indices at pitch 20")
    job.add_argument("--reverse", nargs="+", default=(), type=int, help="IDs to reverse, or 1-based positions for --exports")
    job.add_argument("--stride", type=int, choices=range(1, 13), help="cells per click")
    job.add_argument("--lattice", action="store_true", help="matched sparse clicks, stride 12 by default")
    mode = job.add_mutually_exclusive_group()
    mode.add_argument("--cols", type=int, nargs="+", help="exact grid column index of each click")
    mode.add_argument("--resample", type=int, help="resample by fractional arc over this many cells")
    job.add_argument("--out", type=Path, help="new landmarks file")
    job.set_defaults(fn=_convert)
    back = subs.add_parser("export-points", help="save a new VC3D v1 guide document for inspection")
    back.add_argument("--anchors", type=Path, required=True)
    back.add_argument("--out", type=Path, required=True)
    back.add_argument("--lattice", action="store_true", help="read a sparse lattice")
    back.set_defaults(fn=_export)
