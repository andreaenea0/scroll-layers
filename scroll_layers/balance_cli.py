"""Optional Inpaint support weighting for the refit command."""
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from .balance import balance, validate_support
from .overlap_cli import _digest, _dump
from .refit import refit
from .refit_cli import _paths, _run, _volume, add_refit
from .review import markers
from .tifxyz import _plane, read_tifxyz, write_tifxyz
from .volume import PublicScan


def _dispatch(args):
    if args.inpaint_support is None:
        return _run(args)
    _paths(args)
    original, known, source = read_tifxyz(args.original)
    fill, present, meta = read_tifxyz(args.fill)
    flags = validate_support(_plane(args.inpaint_support), known.shape)
    pitch = 1./float(source["scale"][0])
    for info in (source, meta):
        if not np.allclose(1./np.asarray(info["scale"]), pitch, rtol=0., atol=.01):
            raise ValueError("Use a common isotropic pitch")
    scan, um = _volume(args)
    if um is None:
        raise ValueError("Supply the voxel size for this acquisition")
    for info in (source, meta):
        if ("voxel_size_um" in info and
                not np.isclose(float(info["voxel_size_um"]), um, rtol=0., atol=1e-5)):
            raise ValueError("Surface and volume voxel sizes differ")
    options = dict(pitch=pitch, support=args.support)
    prior = refit(scan, original, fill, voxel_um=um, **options)
    out, valid, rows = balance(scan, original, fill, prior, flags, **options)
    queue = []
    moved = valid & ~known & (out != fill).any(-1)
    for row in rows:
        if row["status"] != "refined":
            continue
        y, x = row["peak_rc"]
        if not moved[y, x]:
            raise ArithmeticError("Marker outside adjustment")
        queue.append(dict(id=row["id"], xyz=out[y, x].tolist(), row=y, col=x,
                          max_shift=row["max_shift"]))
    queue.sort(key=lambda t: -t["max_shift"])
    report = dict(operation="support-weighted CT refit", support=args.support, pitch=pitch,
                  original_sha256=_digest(original), fill_sha256=_digest(fill), voxel_um=um,
                  inpaint_support_sha256=sha256(flags.astype("u1").tobytes()).hexdigest(),
                  original_points=int(known.sum()), changed=int(moved.sum()), review=queue,
                  original_positions_restored=int((original[known] != fill[known]).any(-1).sum()),
                  retained_fill_positions=int((valid & ~known).sum()),
                  omitted_fill_positions=int((present & ~valid).sum()), decisions=rows)
    if isinstance(scan, PublicScan):
        report["volume"] = scan.base
    dest = args.out
    dest.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=dest.parent) as temp:
        path = Path(temp)/"refit"
        path.mkdir()
        _dump(path, "report.json", report)
        if queue:
            doc = markers(queue, 100)
            doc["collections"]["1"]["name"] = "Review weighted CT corrections"
            _dump(path, "inspect.json", doc)
            write_tifxyz(path/"surface.tifxyz", out, valid, pitch=(pitch, pitch),
                         voxel_um=um, metadata={"proposal": report})
        if dest.exists() or dest.is_symlink():
            raise FileExistsError(dest)
        path.rename(dest)
    print(json.dumps(dict(output=str(dest), changed=int(moved.sum()),
                          updated_gaps=len(queue), omitted=report["omitted_fill_positions"])))
    return 0 if queue else 3


def add_weighted_refit(subs):
    add_refit(subs)
    job = subs.choices["refit"]
    job.add_argument("--inpaint-support", type=Path,
                     help="optional original inpaint_support.tif for a smaller adjustment")
    job.set_defaults(fn=_dispatch)
