"""CLI for transferring geometry into empty or already filled gaps."""
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from ._patch import components
from .gap_donor import propose
from .overlap import Donor, refine
from .review import markers
from .tifxyz import read_tifxyz, write_tifxyz


def _digest(p):
    return sha256(p.astype("<f4", copy=False).tobytes()).hexdigest()


def _read(path, pitch=None):
    points, valid, info = read_tifxyz(path)
    steps = 1./np.asarray(info["scale"], dtype=float)
    if not np.allclose(steps, steps[0], atol=.01, rtol=0.):
        raise ValueError("Transfer needs an isotropic chart")
    if pitch is not None and not np.allclose(steps, pitch, atol=.01, rtol=0.):
        raise ValueError("Donor, original and fill must use the same grid pitch")
    return points, valid, float(steps[0])


def _dump(folder, name, data):
    with (folder/name).open("x", encoding="utf-8") as file:
        json.dump(data, file, indent=2, allow_nan=False)
        file.write("\n")


def _run(args):
    inputs = [p.resolve(strict=True) for p in (args.original, args.fill, *args.donor) if p is not None]
    if len(set(inputs)) != len(inputs):
        raise ValueError("Use distinct source and donor directories")
    if not 1 <= len(args.donor) <= 16:
        raise ValueError("Supply 1 to 16 donor meshes")
    folder = args.out
    if folder.exists() or folder.is_symlink():
        raise FileExistsError(folder)
    if any(folder.resolve().is_relative_to(p) for p in inputs):
        raise ValueError("Choose a destination outside every source")
    if args.voxel_um is not None and (not np.isfinite(args.voxel_um) or args.voxel_um <= 0):
        raise ValueError("Supply a finite positive voxel size")

    original, known, pitch = _read(args.original)
    fill = None
    present = known
    restored = 0
    if args.fill is not None:
        fill, present, _ = _read(args.fill, pitch)
        if fill.shape != original.shape or not known.any() or not present[known].all():
            raise ValueError("Fill and original need the same grid and all known vertices")
        difference = np.linalg.norm((original[known]-fill[known]).astype(float), axis=1)
        if np.median(difference) > .25*pitch:
            raise ValueError("Check original and fill registration")
        restored = int((difference > 0.).sum())
    donors, hashes = [], []
    for path in args.donor:
        grid, _, _ = _read(path, pitch)
        donors.append(Donor(grid))
        hashes.append(_digest(grid))
    if fill is None:
        grid, valid, decisions = propose(original, donors, pitch=pitch)
        changes = valid & ~known
    else:
        grid, valid, decisions = refine(original, fill, donors, pitch=pitch)
        changes = valid & ~known & (grid != fill).any(-1)
    queue = []
    accepted = {d["id"]: d for d in decisions if d["status"] == "refined"}
    for index, (sl, mask) in enumerate(components(known), 1):
        if index not in accepted:
            continue
        item = accepted[index]
        if fill is None:
            row, col = item["peak_rc"]
        else:
            delta = np.where(mask, np.linalg.norm(grid[sl]-fill[sl], axis=2), -1.)
            j, i = np.unravel_index(delta.argmax(), delta.shape)
            row, col = int(j+sl[0].start), int(i+sl[1].start)
        if not changes[row, col]:
            raise ArithmeticError("Inspection point outside a changed gap")
        queue.append(dict(id=item["id"], xyz=grid[row, col].tolist(), row=row, col=col,
                          max_shift=item["max_shift"]))
    queue.sort(key=lambda t: -t["max_shift"])
    report = dict(operation="normal distance transfer" if fill is not None else "direct donor",
                  pitch=pitch,
                  original_sha256=_digest(original), fill_sha256=None if fill is None else _digest(fill),
                  donors_sha256=hashes, original_points=int(known.sum()),
                  original_positions_restored=restored,
                  retained_fill_positions=int((valid & ~known).sum()),
                  omitted_fill_positions=int((present & ~valid).sum()),
                  changed=int(changes.sum()), updated_gaps=len(queue),
                  decisions=decisions, review=queue)
    folder.parent.mkdir(exist_ok=True, parents=True)
    with TemporaryDirectory(dir=folder.parent) as temp:
        dest = Path(temp)/"transfer"
        dest.mkdir()
        _dump(dest, "report.json", report)
        if queue:
            doc = markers(queue, 100)
            doc["collections"]["1"]["name"] = "Review donor transfers"
            _dump(dest, "inspect.json", doc)
            write_tifxyz(dest/"surface.tifxyz", grid, valid, pitch=(pitch, pitch),
                         voxel_um=args.voxel_um, metadata={"proposal": report})
        if folder.is_symlink() or folder.exists():
            raise FileExistsError(folder)
        dest.rename(folder)
    print(json.dumps(dict(output=str(folder), updated_gaps=len(queue), changed=report["changed"],
                          omitted_fill_positions=report["omitted_fill_positions"])))
    return 0 if queue else 3


def add_transfer(subs):
    job = subs.add_parser("transfer", help="fill or refine holes from a second trace of the same sheet")
    job.add_argument("--original", required=True, type=Path, help="TIFXYZ before filling")
    job.add_argument("--fill", type=Path, help="optional provisional TIFXYZ on the same grid")
    job.add_argument("--donor", required=True, type=Path, action="append",
                     help="overlapping trace in the same XYZ frame, repeat for more donors")
    job.add_argument("--out", required=True, type=Path, help="new directory for report and proposal")
    job.add_argument("--voxel-um", type=float, help="physical scale of this coordinate system")
    job.set_defaults(fn=_run)
