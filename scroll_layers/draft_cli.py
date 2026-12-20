"""Create independent review drafts and apply edited VC3D point positions."""
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from ._geometry import quadrilaterals
from .adjust import revise, suggestions
from .frames import merge, native_frame
from .lattice import Lattice, _parts, lattice
from .points import _unique, read_collections
from .review import markers
from .scan import NativeScan
from .screen import accepted, observations
from .span import Guides, Span, _window, span
from .tifxyz import read_tifxyz
from .volume import local_array


def _digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _json(path, value):
    path.write_text(json.dumps(value, allow_nan=False, indent=2)+"\n", encoding="utf-8")


def _new(folder):
    if not folder.name or folder.name == "..":
        raise ValueError("Choose a new draft folder")
    if folder.is_symlink() or folder.exists():
        raise FileExistsError(folder)


def _scan(args, original):
    if original is not None and (not isinstance(original, str) or not original.startswith("https://")):
        raise ValueError("A local volume path must be supplied with --volume")
    url = args.volume or original
    if not isinstance(url, str) or not url:
        raise ValueError("Supply the original native volume")
    if "://" in url:
        if not args.cache:
            raise ValueError("Pass --cache for a public volume")
        if original and url.rstrip("/").removesuffix("/0") != original.rstrip("/").removesuffix("/0"):
            raise ValueError("Volume does not match the guide acquisition")
        scan = NativeScan(url, args.cache, fetch=args.fetch, workers=args.workers)
        return scan, scan.base
    if args.fetch:
        raise ValueError("Use --fetch only with the public Vesuvius volume URL")
    if original:
        raise ValueError("Replay a public acquisition with its original URL and --cache")
    return local_array(url), None


def _geometry(scan, anchors, fit):
    cls = Lattice if fit == "lattice" else Guides
    g = cls(anchors["rows"], anchors["cols"], anchors["xyz"])
    prior = np.full(g.shape+(3,), np.nan, dtype="<f4")
    grid = np.full_like(prior, np.nan)

    def capture(a, b, stages):
        prior[a:b+1] = stages["spline"]
        grid[a:b+1] = stages["solution"]

    if fit == "lattice":
        def receive(base, full):
            prior[:] = base
            grid[:] = full
        result = lattice(scan, g, inspect=receive)
    else:
        result = span(scan, g, inspect=capture, fit="register")
    pin = np.zeros(g.shape, bool)
    pin[np.ix_(g.rows-g.rows[0], g.cols-g.cols[0])] = True
    if (not np.array_equal(grid[pin], g.xyz.reshape(-1, 3).astype("<f4"))
            or not np.isfinite(grid).all() or not np.isfinite(prior).all()):
        raise ArithmeticError("Incomplete fit or moved landmark")
    return grid, prior, result.risk.astype("<f4"), pin, g.digest()


def _save(folder, state, meta, records):
    points = state["xyz"]
    ok = state["valid"]
    faces = quadrilaterals(ok)
    if not faces.any():
        print(json.dumps({"faces": 0, "reason": "No complete supported faces. Prior draft unchanged."}))
        return 3
    sites = suggestions(ok, state["risk"], state["fixed"], meta["budget"], policy=meta["policy"])
    info = dict(meta, version=1, sites=sites.tolist(), windows=records, review_uuid=None)
    frame = {"coordinates": meta["coordinates"]} if meta.get("coordinates") else {}
    clean = np.where(ok[..., None], points, -1.)
    result = Span(clean, ok, state["risk"], meta["anchors_sha256"], tuple(records))
    folder.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=folder.parent) as temp:
        dest = Path(temp)/"draft"
        dest.mkdir()
        np.savez(dest/"working.npz", **state)
        info["working_sha256"] = _digest(dest/"working.npz")
        extra = dict(frame, fit=meta["fit"], support=meta["support"], revision=meta["revision"],
                     working_sha256=info["working_sha256"])
        if "transport" in meta:
            extra["transport"] = meta["transport"]
        if meta["volume"]:
            extra["level0_url"] = meta["volume"]
        published = result.save(dest/"surface.tifxyz", voxel_um=meta["voxel_um"], metadata=extra)
        info["surface_uuid"] = published["uuid"]
        if len(sites):
            queue = [{"xyz": points[r, c].tolist()} for r, c in sites]
            doc = markers(queue, 100)
            doc.update(frame)
            collection = doc["collections"]["1"]
            collection["name"] = "Check these positions"
            info["review_uuid"] = collection["uuid"]
            _json(dest/"inspect.json", doc)
        _json(dest/"draft.json", info)
        _new(folder)
        dest.rename(folder)
    print(json.dumps(dict(draft=str(folder), revision=info["revision"], faces=int(faces.sum()),
                          vertices=int(ok.sum()), requests=len(sites), surface_uuid=info["surface_uuid"],
                          review_uuid=info["review_uuid"], changes=info["changes"]), indent=2))
    return 0


def _draft(args):
    from .cli import _spacing
    _new(args.out)
    if not 1 <= args.budget <= 64:
        raise ValueError("Choose a review budget between 1 and 64")
    doc = json.loads(args.anchors.read_bytes(), object_pairs_hook=_unique)
    frame = native_frame(doc, args.volume_id)
    scan, url = _scan(args, doc.get("volume_url"))
    voxel_um = _spacing(url or "", args.voxel_um)
    sampling = None
    if args.fit == "transport":
        from .transport import proposal
        g = Lattice(doc["rows"], doc["cols"], doc["xyz"])
        grid, prior, risk, fixed, sampling = proposal(scan, g, voxel_um)
        digest = g.digest()
    else:
        grid, prior, risk, fixed, digest = _geometry(scan, doc, args.fit)
    limit = 2 if args.support == "compact" else 0
    eligible, levels, records = observations(scan, grid, (limit,))
    ok = accepted(grid.astype(float), prior.astype(float), eligible[limit], levels, limit, fixed)
    meta = dict(volume=url, volume_shape=list(map(int, scan.shape)), support=args.support,
                voxel_um=voxel_um, fit=args.fit, anchors_sha256=digest, policy=args.policy,
                budget=args.budget, changes=[], revision=0, **frame)
    if sampling is not None:
        meta["transport"] = sampling
    return _save(args.out, dict(xyz=grid, prior=prior, risk=risk, fixed=fixed, valid=ok), meta, records)


def _read(folder):
    meta = json.loads((folder/"draft.json").read_bytes(), object_pairs_hook=_unique)
    data = folder/"working.npz"
    if (meta["version"] != 1 or meta["support"] not in ("strict", "compact")
            or data.stat().st_size > 32*1024**2 or meta["working_sha256"] != _digest(data)):
        raise ValueError("Incompatible or damaged draft")
    with np.load(data, allow_pickle=False) as archive:
        state = dict(archive)
    points, valid, info = read_tifxyz(folder/"surface.tifxyz")
    if (meta["surface_uuid"] != info["uuid"] or merge(meta) != merge(info)
            or info["working_sha256"] != meta["working_sha256"]
            or info["fit"] != meta["fit"] or info.get("transport") != meta.get("transport")
            or info["support"] != meta["support"] or info["revision"] != meta["revision"]
            or info["span"]["windows"] != meta["windows"]
            or info.get("level0_url") != meta.get("volume")
            or not np.array_equal(valid, state["valid"])
            or not np.array_equal(points[valid], state["xyz"][valid])):
        raise ValueError("The proposed surface changed. Start from the original draft.")
    sites = suggestions(valid, state["risk"], state["fixed"], meta["budget"], policy=meta["policy"])
    if sites.tolist() != meta["sites"]:
        raise ValueError("Changed correction sites")
    return state, meta


def _changes(file, state, info):
    groups = read_collections(file)
    if set(groups) != {1} or groups[1].get("uuid") != info["review_uuid"]:
        raise ValueError("Choose edited coordinates from the same review collection")
    group = groups[1]
    if merge(group) != merge(info):
        raise ValueError("The review volume or coordinate scale changed")
    points = group["points"]
    if set(points) != {str(i+1) for i in range(len(info["sites"]))}:
        raise ValueError("Keep every point and its original numeric ID")
    sites = np.array(info["sites"], dtype=int).reshape(-1, 2)
    locs = [points[str(i+1)]["p"] for i in range(len(sites))]
    if any(not isinstance(p, list) or len(p) != 3 or
           any(type(x) not in (int, float) or not 0 <= x < 2**30 for x in p) for p in locs):
        raise ValueError("Invalid native XYZ")
    updated = np.array(locs, dtype="<f4").reshape(-1, 3)
    old = state["xyz"][tuple(sites.T)]
    moved = np.any(updated != old, axis=1)
    if not moved.any():
        raise ValueError("No changed positions at TIFXYZ precision")
    return sites[moved], updated[moved]


def _verify_ct(scan, grid, info):
    if list(scan.shape) != info["volume_shape"]:
        raise ValueError("Different CT shape")
    records = info["windows"]
    layout = list(_parts(grid.astype(float), np.array(scan.shape)))
    if len(layout) != len(records):
        raise ValueError("Different CT tiling")
    for ((a, b, c, d), _, _, keys), rec in zip(layout, records):
        win = _window(scan, keys)
        if (rec["rows"] != [a, b-1] or rec["cols"] != [c, d-1] or win.sha256 != rec["ct_sha256"]):
            raise ValueError("CT evidence differs from the original review draft")
        del win


def _revise(args):
    _new(args.out)
    state, info = _read(args.draft)
    native_frame(info, args.volume_id)
    sites, values = _changes(args.edited, state, info)
    scan, url = _scan(args, info["volume"])
    if url != info["volume"]:
        raise ValueError("Use the same volume type and acquisition")
    _verify_ct(scan, state["xyz"], info)
    level = 2 if info["support"] == "compact" else 0
    xyz, ok, fixed, records = revise(scan, state["xyz"], state["prior"].astype(float), state["valid"],
                                     state["fixed"], sites, values, limit=level)
    changes = [dict(row=int(r), col=int(c), original=state["xyz"][r, c].tolist(),
                    edited=xyz[r, c].tolist(), retained=bool(ok[r, c])) for r, c in sites]
    metadata = dict(info, revision=info["revision"]+1, previous=info["surface_uuid"], changes=changes)
    updated = dict(state, xyz=xyz.astype("<f4"), fixed=fixed, valid=ok)
    return _save(args.out, updated, metadata, records)


def add_draft(subs):
    create = subs.add_parser("draft", help="trace a CT sheet with a queue of editable review markers")
    create.add_argument("--anchors", type=Path, required=True, help="known sparse XYZ positions")
    create.add_argument("--fit", choices=("lattice", "register", "transport"), default="lattice",
                        help="transport uses native normal profiles and requires a voxel size")
    create.add_argument("--voxel-um", type=float)
    create.add_argument("--budget", type=int, default=16, help="review markers, 1 to 64")
    create.add_argument("--policy", choices=("mixed", "uniform", "risk"), default="mixed")
    create.add_argument("--support", choices=("strict", "compact"), default="strict",
                        help="compact assumes small isolated zero components are clipped CT intensities")
    create.set_defaults(fn=_draft)
    change = subs.add_parser("revise", help="apply edited inspection positions and recheck CT support")
    change.add_argument("--draft", type=Path, required=True, help="unchanged earlier review folder")
    change.add_argument("--edited", type=Path, required=True, help="VC3D v1 file with moved points and stable IDs")
    change.set_defaults(fn=_revise)
    for job in (create, change):
        job.add_argument("--volume", help="local native scan, or original public URL")
        job.add_argument("--volume-id", help="confirm the level-zero metadata.json id")
        job.add_argument("--cache", type=Path, help="public CT cache directory")
        job.add_argument("--workers", type=int, default=4, help="HTTP reader threads")
        job.add_argument("--fetch", action="store_true", help="permit public CT downloads")
        job.add_argument("--out", type=Path, required=True, help="new review folder")
