"""Package new TIFXYZ geometry with VC's own importer. Never open a user's store."""
import errno
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
from tempfile import NamedTemporaryFile, TemporaryDirectory
import uuid

import numpy as np

from ._geometry import quadrilaterals
from .frames import merge, native_frame
from .points import _identifier, _unique, read_collections
from .tifxyz import _plane, read_tifxyz, write_tifxyz


def _mesh(path, volume):
    xyz, ok, meta = read_tifxyz(path)
    if meta != json.loads((path/"meta.json").read_bytes(), object_pairs_hook=_unique):
        raise ValueError("Invalid metadata")
    native_frame(meta, volume)
    # This operation only packages an explicit proposal. There is no
    # implicit conversion from legacy masks, auxiliary channels or UVs.
    allowed = {"meta.json", "x.tif", "y.tif", "z.tif", "mask.tif"}
    if ({p.name for p in path.iterdir()} != allowed
            or not quadrilaterals(ok).any() or any(p.is_symlink() for p in path.iterdir())):
        raise ValueError("Expected one canonical TIFXYZ proposal with at least one complete face")
    mask = _plane(path/"mask.tif", mask=True)
    if mask.dtype != np.uint8 or not np.array_equal(mask, ok.astype(np.uint8)*255):
        raise ValueError("Expected a 0/255 vertex mask consistent with stored XYZ")
    for a, axis in enumerate("xyz"):
        raw = _plane(path/(axis+".tif"))
        if raw.dtype.kind != "f" or raw.dtype.itemsize != 4 or not np.array_equal(raw, xyz[..., a]):
            raise ValueError("Expected float32 XYZ, with -1 sentinels")
    return xyz, ok, meta


def _collection(path, volume, xyz, ok):
    groups = read_collections(path)
    if set(groups) != {1} or not groups[1]["points"]:
        raise ValueError("Expected one nonempty review collection with ID 1")
    group = groups[1]
    native_frame(group, volume)
    points = {}
    locations = {tuple(p) for p in xyz[ok].tolist()}
    for key, site in group["points"].items():
        if not isinstance(site, dict) or _identifier(key) >= 2**63:
            raise ValueError("Unexpected review point")
        p = site.get("p")
        if (not isinstance(p, list) or len(p) != 3 or any(type(x) not in (int, float) for x in p)
                or tuple(p) not in locations):
            raise ValueError("Review point does not match an accepted surface vertex")
        if set(site).difference(("p", "wind_a", "creation_time")) or site.get("wind_a") is not None:
            raise ValueError("Only unedited Scroll Layers review markers can be packed")
        if site.get("creation_time", 0) != 0:
            raise ValueError("Unexpected review marker creation time")
        points[key] = dict(p=p, creation_time=0, wind_a=None)
    if {int(k) for k in points} != set(range(1, len(points)+1)):
        raise ValueError("Expected consecutive review point IDs starting at 1")
    return dict(uuid=str(uuid.uuid4()), name="Inspect these surface tiles", points=points,
                color=[1., .48, .07], metadata={"winding_is_absolute": False})


def _execute(executable, cwd, *args):
    result = subprocess.run([str(executable), *args], cwd=cwd, stdin=subprocess.DEVNULL,
                            capture_output=True, check=False)
    if result.returncode:
        reason = result.stderr[-1000:].decode("utf-8", errors="replace").strip()
        raise OSError(f"{executable.name} failed ({result.returncode}) {reason}")


def _new(path):
    if path.suffix != ".vcobj":
        raise ValueError("Expected a new .vcobj file")
    for append in ("", "-wal", "-journal", "-shm"):
        entry = path.with_name(path.name+append)
        if entry.exists() or entry.is_symlink():
            raise FileExistsError(entry)


def _digest(path):
    check = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024*1024), b""):
            check.update(chunk)
    return check.hexdigest()


def _publish(db, out):
    """Prefer atomic publication. Fall back to an exclusive copy on network mounts."""
    digest = _digest(db)
    with NamedTemporaryFile(dir=out.parent, prefix=".vcobj-") as stage:
        with db.open("rb") as src:
            shutil.copyfileobj(src, stage)
        stage.flush()
        if _digest(Path(stage.name)) != digest:
            raise OSError("Store copy mismatch")
        _new(out)
        try:
            os.link(stage.name, out)
        except OSError as exc:
            if exc.errno not in (errno.ENOTSUP, errno.EPERM, errno.ENOSYS, errno.EINVAL, errno.EXDEV):
                raise
            # The exclusive target may become visible before completion.
            # Readers on these systems should wait for the CLI's success.
            _new(out)
            with db.open("rb") as source, out.open("xb") as target:
                shutil.copyfileobj(source, target)
            if _digest(out) != digest:
                raise OSError("Incomplete store copy. Discard the partial destination.")
    return digest


def _draft_source(folder, volume):
    """Bind the unedited ordered requests to this draft and its native frame."""
    from .draft_cli import _read
    state, info = _read(folder)
    frame = {"volume_uuid": volume, "scale_factor": 1}
    if merge(info) != frame or not info["sites"]:
        raise ValueError("Create a draft with a matching --volume-id and review positions")
    path = folder/"inspect.json"
    if path.is_symlink() or (folder/"surface.tifxyz").is_symlink():
        raise ValueError("Select the original draft inputs")
    groups = read_collections(path)
    if set(groups) != {1} or merge(groups[1]) != frame:
        raise ValueError("Review collection and draft volume do not match")
    identifier = groups[1].get("uuid")
    if (not isinstance(identifier, str) or identifier != info["review_uuid"]
            or str(uuid.UUID(identifier, version=4)) != identifier):
        raise ValueError("Use the original draft collection")
    positions = {str(i): state["xyz"][r, c].tolist()
                 for i, (r, c) in enumerate(info["sites"], 1)}
    if {k: v.get("p") for k, v in groups[1]["points"].items() if isinstance(v, dict)} != positions:
        raise ValueError("Draft markers moved or changed order")
    return identifier, positions, info["surface_uuid"]


def package(surface, volume, out, binaries, points=None, *, draft=None):
    """Use trusted VC binaries, then re-export and compare a self-contained database."""
    _new(out)
    binaries = binaries.resolve(strict=True)
    ingest = binaries/"vc_object_ingest"
    export = binaries/"vc_object_export"
    if not all(p.is_file() and os.access(p, os.X_OK) for p in (ingest, export)):
        raise FileNotFoundError("Pass the trusted bin directory containing vc_object_ingest and vc_object_export")
    if not isinstance(volume, str) or not volume.strip() or "\0" in volume:
        raise ValueError("Pass the volume id from the public metadata catalog")
    frame = {"volume_uuid": volume, "scale_factor": 1}
    if draft is not None:
        if surface is not None or points is not None:
            raise ValueError("Use --draft alone to keep its original marker identity")
        identifier, positions, original = _draft_source(draft, volume)
        surface = draft/"surface.tifxyz"
        points = draft/"inspect.json"
    xyz, ok, meta = _mesh(surface, volume)
    group = _collection(points, volume, xyz, ok) if points else None
    if draft is not None:
        if (meta["uuid"] != original or
                {k: v["p"] for k, v in group["points"].items()} != positions):
            raise ValueError("Draft changed during packaging")
        group.update(uuid=identifier, name="Check these positions")
    out.parent.mkdir(parents=True, exist_ok=True)
    # The native exporter uses a no-replace rename, unavailable on some mounts.
    with TemporaryDirectory() as temp:
        dest = Path(temp).resolve()
        db = dest/"packed.vcobj"
        with TemporaryDirectory(dir=dest) as scratch:
            src = Path(scratch)
            # Do not let the importer enumerate the caller's directories or
            # copy unknown source fields, channel names or external links.
            saved = write_tifxyz(src/"surface.tifxyz", xyz, ok, pitch=1./np.asarray(meta["scale"]),
                                 voxel_um=meta.get("voxel_size_um"), metadata={"coordinates": frame})
            args = ["--db", db.name, "--author", "Scroll Layers", "--no-progress",
                    "--volume-uuid", volume, "--scale-factor", "1", "--surface", "surface.tifxyz"]
            if group:
                payload = {"vc_pointcollections_json_version": "1", "collections": {"1": group},
                           "coordinates": frame}
                (src/"review.json").write_text(json.dumps(payload, allow_nan=False), encoding="utf-8")
                args += ["--point-collections", "review.json"]
            _execute(ingest, src, *args)
            # Move only the DB. Verify without its WAL or source geometry.
            (src/db.name).rename(db)
        if not db.is_file() or db.is_symlink() or db.stat().st_size == 0:
            raise OSError("No standalone VC object store produced")
        _execute(export, dest, "--db", db.name, "--uuid", saved["uuid"], "--output", "check.tifxyz")
        mesh, mask, rec = read_tifxyz(dest/"check.tifxyz")
        if (rec["uuid"] != saved["uuid"] or merge(rec) != frame or rec["scale"] != meta["scale"]
                or not np.array_equal(mask, ok) or not np.array_equal(mesh, xyz)
                or not np.array_equal(_plane(dest/"check.tifxyz/mask.tif", mask=True), ok.astype(np.uint8)*255)):
            raise OSError("VC surface round trip mismatch")
        if group:
            _execute(export, dest, "--db", db.name, "--uuid", group["uuid"], "--output", "check.json")
            groups = read_collections(dest/"check.json")
            positions = {key: item["p"] for key, item in group["points"].items()}
            if (set(groups) != {1} or groups[1]["uuid"] != group["uuid"] or merge(groups[1]) != frame
                    or {key: item["p"] for key, item in groups[1]["points"].items()} != positions):
                raise OSError("VC review points round trip mismatch")
        digest = _publish(db, out)
    return dict(store=str(out), sha256=digest, volume_uuid=volume, scale_factor=1, surface_uuid=saved["uuid"],
                vertices=int(ok.sum()), faces=int(quadrilaterals(ok).sum()),
                review_uuid=group["uuid"] if group else None, markers=len(group["points"]) if group else 0)


def _store(args):
    record = package(args.surface, args.volume_id, args.out, args.bin, args.review_points, draft=args.draft)
    print(json.dumps(record, indent=2))
    return 0


def add_store(subs):
    tool = subs.add_parser("vc3d-store", help="create and verify a new standalone VC object store")
    source = tool.add_mutually_exclusive_group(required=True)
    source.add_argument("--surface", type=Path, help="Scroll Layers TIFXYZ proposal")
    source.add_argument("--draft", type=Path, help="pack an original draft and preserve its review UUID")
    tool.add_argument("--volume-id", required=True, help="native volume catalog id, required even for local data")
    tool.add_argument("--review-points", type=Path, help="optional unedited review.json from span")
    tool.add_argument("--bin", type=Path, required=True, help="trusted build/bin of vc_object_store")
    tool.add_argument("--out", type=Path, required=True, help="new .vcobj file, never an existing store")
    tool.set_defaults(fn=_store)
