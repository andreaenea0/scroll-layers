"""Return one saved local VC3D surface to native coordinates in a new directory."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import uuid

import numpy as np
import tifffile

from .ink_region import source, slices
from .ink_store import libraries


def command(app, writer):
    lib = libraries(app)
    return [lib / "ld-linux-x86-64.so.2", "--library-path", lib, writer.resolve(strict=True)]


def read_grid(cmd, store, ident, *, channels=False):
    data = subprocess.run(
        [*cmd, "--read", store, ident], check=True, stdout=subprocess.PIPE, timeout=60
    ).stdout
    head, raw = data.split(b"\n", 1)
    info = json.loads(head)
    if info.get("protocol") != 2:
        raise ValueError("Rebuild ink-store before exporting edited masks")
    h, w = info["rows"], info["cols"]
    if (
        info["uuid"] != ident
        or not (2 <= h <= 2048 and 2 <= w <= 2048)
        or len(raw) != h * w * (12 + info["has_mask"] + info["has_exclusions"])
    ):
        raise ValueError("Check saved surface shape and ID")
    scale = np.array(info["scale"], dtype=float)
    if scale.shape != (2,) or not np.isfinite(scale).all() or scale.min() <= 0:
        raise ValueError("Check saved scale")
    xyz = np.frombuffer(raw, "<f4", count=h * w * 3).reshape(h, w, 3)
    stored = (xyz != -1).any(-1)
    ok = stored.copy()
    offset = h * w * 12
    if info["has_mask"]:
        mask = np.frombuffer(raw, "u1", count=h * w, offset=offset).reshape(h, w)
        ok &= mask > 0
        offset += h * w
    exclude = np.zeros((h, w), "u1")
    if info["has_exclusions"]:
        exclude[:] = np.frombuffer(raw, "u1", count=h * w, offset=offset).reshape(h, w)
        if info["has_mask"] and np.any(ok & (exclude != 0)):
            raise ValueError(
                "A visible vertex is also marked as excluded. Resolve the saved edit first."
            )
        ok &= exclude == 0
    # Masked, stored coordinates are intentional holes even on versions
    # predating the dedicated marker. Do not mark the ordinary empty padding.
    hidden = stored & ~ok
    exclude[hidden & (exclude == 0)] = 255
    if channels:
        return info, xyz, ok, stored, exclude
    return info, xyz, ok


def select(cmd, store, rank=None, surface=None, *, channels=False):
    raw = subprocess.run(
        [*cmd, "--list", store], check=True, stdout=subprocess.PIPE, timeout=45
    ).stdout
    entries = json.loads(raw)
    if rank is not None:
        entries = [e for e in entries if e["name"] == f"Ink rank {rank:02d}"]
    if surface:
        entries = [e for e in entries if e["uuid"] == surface]
    if len(entries) != 1:
        raise ValueError(
            "Choose exactly one current grid by --rank or --surface UUID. Matches " + str(entries)
        )
    return read_grid(cmd, store, entries[0]["uuid"], channels=channels)


def bind(project, scan, volume):
    geometry = json.loads((project / "coordinates.json").read_bytes())
    raw = source(project / "ct.zarr")
    meta = json.loads((project / "ct.zarr" / "meta.json").read_bytes())
    offset = np.array(geometry["add_to_local_xyz"])
    vol = source(scan)
    if (
        offset.shape != (3,)
        or offset.dtype.kind not in "iu"
        or np.any(offset < 0)
        or raw.shape != (256,) * 3
    ):
        raise ValueError("Check local volume and XYZ offset")
    start = offset[::-1].astype(np.int64)
    if np.any(start < 0) or np.any(start > np.array(vol.shape) - 256):
        raise ValueError("The original scan does not contain this crop")
    block = np.ascontiguousarray(vol[slices(start, start + 256)])
    if block.min() == block.max() or not np.array_equal(block, raw[:]):
        raise ValueError("Raw CT mismatch at project origin. Check scan, level and saved project.")
    decl = scan / "meta.json"
    if decl.is_file():
        native = json.loads(decl.read_bytes())
        uid = native.get("uuid")
        if uid and volume and volume != uid:
            raise ValueError("Volume ID does not match the scan metadata")
        volume = uid or volume
        if native.get("voxelsize") and not np.isclose(
            float(native["voxelsize"]), float(geometry["voxel_um"]), rtol=0.001
        ):
            raise ValueError("Voxel size does not match the local project")
    if not isinstance(volume, str) or not volume.strip():
        raise ValueError("Give --volume-id matching the CT in the original VC3D project")
    return offset, hashlib.sha256(block).hexdigest(), meta["uuid"], volume, list(vol.shape[::-1])


def return_surface(project, scan, output, *, app, writer, volume=None, rank=None, surface=None):
    if output.exists():
        raise FileExistsError(output)
    cmd = command(app, writer)
    offset, digest, base, volume, shape = bind(project, scan, volume)
    info, xyz, ok, stored, exclude = select(
        cmd, project / "surfaces.vcobj", rank, surface, channels=True
    )
    binding = info["coordinates"]
    if binding.get("volume_uuid") != base or binding.get("scale_factor") != 1:
        raise ValueError("Select a surface bound to the local CT, at scale 1")
    if not np.all((xyz[stored] >= 0) & (xyz[stored] <= 255)):
        raise ValueError("A stored vertex fell outside the 256-cubed review")
    faces = ok[1:, 1:] & ok[:-1, 1:] & ok[1:, :-1] & ok[:-1, :-1]
    if not faces.any():
        raise ValueError("There are no complete cells left")
    native = np.where(ok[..., None], xyz + offset, -1).astype("<f4")
    # Keep recoverable hidden coordinates behind validity in VC3D. A plain
    # XYZ reader should also see holes, so the TIFF planes use -1 there.
    points = np.where(stored[..., None], xyz + offset, -1).astype("<f4")
    with_valid = bool(info["has_mask"] or np.any(stored & ~ok))
    with_exclusions = bool(info["has_exclusions"] or np.any(exclude))
    auxiliary = (ok.astype("u1").tobytes() if with_valid else b"") + (
        exclude.tobytes() if with_exclusions else b""
    )
    delta = float(np.max(np.abs(points[stored] - offset - xyz[stored])))
    record = dict(
        local_surface=info["uuid"],
        local_revision=info["revision"],
        local_geometry=info["geometry"],
        offset_xyz=offset.tolist(),
        raw_sha256=digest,
        local_volume=base,
        other_channels_omitted=info["ignored"],
        hidden_coordinates=int((stored & ~ok).sum()),
        growth_exclusions=int(np.count_nonzero(exclude)),
        validity_channel=with_valid,
        vertices=int(ok.sum()),
        faces=int(faces.sum()),
        max_rounding_voxels=delta,
    )
    target = str(uuid.uuid4())
    bounds = [fn(native[ok], axis=0).tolist() for fn in (np.min, np.max)]
    binding = dict(volume_uuid=volume, scale_factor=1.0)
    grid = dict(
        format="tifxyz",
        type="seg",
        scale=info["scale"],
        uuid=target,
        bbox=bounds,
        volume=volume,
        coordinates=binding,
        provenance=dict(tool="scroll-layers", parameters=record, sources=[]),
    )
    entry = dict(
        volume=volume,
        uuid=target,
        name="Native " + info["name"],
        rows=ok.shape[0],
        cols=ok.shape[1],
        shape_xyz=shape,
        scale=info["scale"],
        return_record=record,
        with_valid=with_valid,
        with_growth_exclusions=with_exclusions,
    )
    output.mkdir(parents=True, exist_ok=False)
    db = output / "surfaces.vcobj"
    subprocess.run(
        [*cmd, "--native", db],
        input=(json.dumps([entry]) + "\n").encode() + points.tobytes() + auxiliary,
        check=True,
        stdout=subprocess.PIPE,
        timeout=60,
    )
    final, back, keep, present, exclusions = read_grid(cmd, db, target, channels=True)
    if (
        final["coordinates"] != binding
        or final["scale"] != info["scale"]
        or not np.array_equal(keep, ok)
        or not np.array_equal(back, points)
        or final["has_mask"] != with_valid
        or final["has_exclusions"] != with_exclusions
        or not np.array_equal(stored, present)
        or not np.array_equal(exclusions, exclude)
    ):
        raise RuntimeError("The new store did not pass the read-back check")
    dest = output / "surface.tifxyz"
    dest.mkdir()
    for k, c in enumerate("xyz"):
        tifffile.imwrite(dest / (c + ".tif"), native[..., k], metadata=None)
    if with_valid or with_exclusions:
        tifffile.imwrite(dest / "mask.tif", ok.astype("u1") * 255, metadata=None)
    if with_exclusions:
        tifffile.imwrite(dest / "growth_exclusions.tif", exclude, metadata=None)
    (dest / "meta.json").write_text(json.dumps(grid, indent=2, allow_nan=False) + "\n")
    result = dict(uuid=target, volume=volume, **record)
    (output / "return.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "project", type=Path, help="Directory from ink_view, after saving and closing"
    )
    parser.add_argument(
        "scan", type=Path, help="Native, level-zero ZYX scan or Zarr group with array 0"
    )
    parser.add_argument("output", type=Path, help="New output directory")
    parser.add_argument(
        "--volume-id", help="Original VC3D volume ID if missing from the Zarr metadata"
    )
    parser.add_argument(
        "--appimage", type=Path, required=True, help="Extracted squashfs-root/AppRun"
    )
    parser.add_argument(
        "--writer", type=Path, required=True, help="Rebuild ink-store with --read support"
    )
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--rank", type=int, help="Choose by unchanged Ink rank name")
    group.add_argument("--surface", help="Choose by local surface UUID, including renamed surfaces")
    args = parser.parse_args()
    result = return_surface(
        args.project,
        args.scan,
        args.output,
        app=args.appimage,
        writer=args.writer,
        volume=args.volume_id,
        rank=args.rank,
        surface=args.surface,
    )
    print(json.dumps(result, allow_nan=False))


if __name__ == "__main__":
    main()
