"""Prepare one review point and two possible outcomes for a seven-point extension."""
import argparse
from contextlib import redirect_stdout
import io
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from .proposals import _extend, _read, central, select
from .review import markers
from .spot import locations, pick, trim
from .tifxyz import write_tifxyz


def _write(path, value):
    with path.open("x", encoding="utf-8") as file:
        json.dump(value, file, allow_nan=False, indent=2)
        file.write("\n")


def _prepare(args, stage):
    # Reuse the acquisition, heading, spacing and common-start checks of choose.
    candidate = stage/"candidate.tifxyz"
    job = argparse.Namespace(**vars(args))
    job.policy, job.min_width, job.out = "longer", 0, candidate
    capture = io.StringIO()
    with redirect_stdout(capture):
        code = _extend(job)
    decision = json.loads(capture.getvalue())
    decision.pop("surface", None)
    if code == 3:
        return decision, 3
    chosen, info = _read(candidate)
    if args.first:
        first = _read(args.first)[0]
    else:
        with np.load(args.native_grid, allow_pickle=False) as data:
            first = (data["accepted_xyz"], data["accepted_ok"])
    extra = _read(args.extra)[0]
    i, _ = select(first, extra)
    other = (first, extra)[1-i]
    if decision["selected"] != ("first", "extra")[i]:
        raise ArithmeticError("Input choice changed")
    sites = locations(chosen, other)
    index = pick(sites)
    if index is None:
        return dict(decision, reason="No complete central face to inspect"), 3
    r, c, xyz, _, distance, separation = sites
    row, col = int(r[index]), int(c[index])
    point = dict(row=row, col=col, xyz=xyz[index].tolist())
    doc = markers([point], 100)
    doc["collections"]["1"]["name"] = "Check continuation at this face"
    _write(stage/"inspect.json", doc)
    if np.isfinite(distance[index]):
        point.update(distance=float(distance[index]), normal_separation=float(separation[index]))
    cut, valid = trim(chosen, row, col)
    count = central(cut, valid)
    report = dict(decision, marker=point, candidate_faces=len(r), trimmed_faces=count)
    if count:
        write_tifxyz(stage/"if-rejected.tifxyz", cut, valid, pitch=(10., 20.),
                     voxel_um=info.get("voxel_size_um"), metadata={"review": report})
    return report, 0


def _run(args):
    out = args.out
    if out.exists() or out.is_symlink():
        raise FileExistsError(out)
    sources = (args.first or args.native_grid, args.extra)
    if any(out.resolve().is_relative_to(p.resolve(strict=True)) for p in sources):
        raise ValueError("Keep the review directory outside the sources")
    out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out.parent) as temp:
        stage = Path(temp)/"review"
        stage.mkdir()
        record, code = _prepare(args, stage)
        _write(stage/"report.json", record)
        if out.exists() or out.is_symlink():
            raise FileExistsError(out)
        stage.rename(out)
    print(json.dumps(record, allow_nan=False))
    return code


def add_spot(subs):
    job = subs.add_parser("check-edge", help="place one VC3D review point on a chosen extension")
    first = job.add_mutually_exclusive_group(required=True)
    first.add_argument("--first", type=Path, help="first TIFXYZ continuation")
    first.add_argument("--native-grid", type=Path, help="CT accept grid.npz")
    job.add_argument("--extra", type=Path, required=True, help="second TIFXYZ continuation")
    job.add_argument("--out", type=Path, required=True, help="new directory for both outcomes")
    job.add_argument("--voxel-um", type=float, help="native micrometers per voxel")
    job.set_defaults(fn=_run)
