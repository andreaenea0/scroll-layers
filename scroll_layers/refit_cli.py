"""CLI for checking and adjusting an existing Inpaint result against CT."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from .overlap_cli import _digest, _dump
from .refit import refit
from .review import markers
from .scan import NativeScan
from .tifxyz import read_tifxyz, write_tifxyz
from .volume import PublicScan, _HOST, _metadata, _request, _write, local_array


NINE = "20250820154339-2.401um-0.3m-77keV-masked.zarr"
NINE_URL = f"https://{_HOST}/PHerc0009B/volumes/{NINE}/2"


class NineScan(PublicScan):
    """The specific PHerc.9B level-two frame used by the public gap comparisons."""

    def __init__(self, cache, *, fetch=False, workers=4):
        self.base = NINE_URL
        self.path = Path(cache)/"volumes"/"PHerc0009B"/NINE/"2"
        if type(workers) is not int or not 1 <= workers <= 16:
            raise ValueError("Supply 1 to 16 workers")
        self.fetch = fetch is True
        self.workers = workers
        metadata = self.path/".zarray"
        if not metadata.is_file() and self.fetch:
            data = _request(self.base+"/.zarray", 65536)
            _metadata(data)
            _write(metadata, data)
        if metadata.stat().st_size > 65536:
            raise ValueError("Oversized CT metadata")
        self.shape = _metadata(metadata.read_bytes())
        if tuple(self.shape) != (7278, 7065, 7065):
            raise ValueError("Unexpected PHerc.9B level-two shape")


def _volume(args):
    from .cli import _spacing
    if "://" in args.volume:
        if not args.cache:
            raise ValueError("Supply a cache for public scans")
        if args.volume.rstrip("/") == NINE_URL:
            scan = NineScan(args.cache, fetch=args.fetch, workers=args.workers)
            if args.voxel_um is not None and not np.isclose(args.voxel_um, 9.604, rtol=0., atol=1e-5):
                raise ValueError("PHerc.9B level two uses 9.604 µm")
            return scan, 9.604
        scan = NativeScan(args.volume, args.cache, fetch=args.fetch, workers=args.workers)
        return scan, _spacing(scan.base, args.voxel_um)
    if args.fetch:
        raise ValueError("Local input cannot use --fetch")
    return local_array(args.volume), _spacing("", args.voxel_um)


def _paths(args):
    inputs = [p.resolve(strict=True) for p in (args.original, args.fill)]
    if inputs[0] == inputs[1]:
        raise ValueError("Use distinct original and fill")
    if "://" not in args.volume:
        inputs.append(Path(args.volume).resolve(strict=True))
    for path in (args.out, args.cache):
        if path and any(path.resolve().is_relative_to(p) for p in inputs):
            raise ValueError("Choose paths outside the source surfaces and local volume")
    if args.out.exists() or args.out.is_symlink():
        raise FileExistsError(args.out)


def _run(args):
    _paths(args)
    base, known, source = read_tifxyz(args.original)
    fill, present, meta = read_tifxyz(args.fill)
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
    out, valid, rows = refit(scan, base, fill, pitch=pitch, voxel_um=um, support=args.support)
    changed = valid & ~known & (out != fill).any(-1)
    queue = []
    for rec in rows:
        if rec["status"] == "refined":
            y, x = rec["peak_rc"]
            if not changed[y, x]:
                raise ArithmeticError("Marker outside correction")
            queue.append(dict(id=rec["id"], xyz=out[y, x].tolist(), row=y, col=x,
                              max_shift=rec["max_shift"]))
    queue.sort(key=lambda t: -t["max_shift"])
    report = dict(operation="CT refit", original_sha256=_digest(base), fill_sha256=_digest(fill),
                  original_points=int(known.sum()), changed=int(changed.sum()),
                  original_positions_restored=int((base[known] != fill[known]).any(-1).sum()),
                  retained_fill_positions=int((valid & ~known).sum()),
                  omitted_fill_positions=int((present & ~valid).sum()), support=args.support,
                  voxel_um=um, pitch=pitch, decisions=rows, review=queue)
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
            doc["collections"]["1"]["name"] = "Review CT corrections"
            _dump(path, "inspect.json", doc)
            write_tifxyz(path/"surface.tifxyz", out, valid, pitch=(pitch, pitch),
                         voxel_um=um, metadata={"proposal": report})
        if dest.exists() or dest.is_symlink():
            raise FileExistsError(dest)
        path.rename(dest)
    print(json.dumps(dict(output=str(dest), changed=int(changed.sum()),
                          updated_gaps=len(queue), omitted=report["omitted_fill_positions"])))
    return 0 if queue else 3


def add_refit(subs):
    job = subs.add_parser("refit", help="adjust bounded Inpaint proposals against raw CT")
    job.add_argument("--original", required=True, type=Path, help="before filling")
    job.add_argument("--fill", required=True, type=Path, help="provisional TIFXYZ")
    job.add_argument("--out", required=True, type=Path, help="new directory")
    job.add_argument("--volume", required=True, help="local Zarr, ZYX uint8 .npy or public CT URL")
    job.add_argument("--voxel-um", type=float, help="8 to 10 µm per input voxel")
    job.add_argument("--support", choices=("strict", "compact"), default="strict")
    job.add_argument("--cache", type=Path, help="public CT cache")
    job.add_argument("--fetch", action="store_true", help="allow public CT downloads")
    job.add_argument("--workers", type=int, default=4, help="parallel download threads")
    job.set_defaults(fn=_run)
