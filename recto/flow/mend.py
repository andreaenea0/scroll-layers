"""Propose bounded repairs on a native pitch-20 TIFXYZ. Work on a new copy."""

import argparse
import hashlib
import json
import re
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import tifffile
from scipy import ndimage as ndi

from recto.flow.volume import Volumes
from recto.winding.data import sample, source_file
from scroll_layers.dense import interpolate
from scroll_layers.profile_match import propose
from scroll_layers.review import markers
from scroll_layers.tifxyz import read_tifxyz, write_tifxyz

EXAMPLE = "PHerc0814/segments/20250929040153-auto_grown_20250929040153260/mesh/20250929040153-on-20250804134230-9.362um.tifxyz"
EXAMPLE_PINS = {
    "meta.json": [291, "3ed15b457647d2eaa473d63f3748865f8292e69b987dad0148969a72a7101d09"],
    "x.tif": [377798, "bf640eb92993068ea3708c449da0067930461811ba1352ca004b5e7c723d71ea"],
    "y.tif": [377798, "768e06a28cc4fed1876b76111a82d003ccca16a167ab4669548c31e79d8296f7"],
    "z.tif": [377798, "30291ad916cea20b6e2c24761833990a4123c52e0ebd01d2f897ccf755d63bf7"],
}


class Unsupported(Exception):
    """No complete set of in-bounds profiles."""


def example(cache, online):
    for name, (n, sha) in EXAMPLE_PINS.items():
        path = source_file(EXAMPLE + "/" + name, cache, online)
        if path.stat().st_size != n or hashlib.sha256(path.read_bytes()).hexdigest() != sha:
            raise ValueError(f"Check example {name}")
    return Path(cache) / EXAMPLE


def reader(scan, cache, online=False, local=None):
    if not re.fullmatch(r"PHerc[A-Za-z0-9]+-[0-9]{14}", scan):
        raise ValueError(
            "Supply the scroll and exact acquisition date, e.g. PHerc0814-20250804134230"
        )
    name, date = scan.split("-")
    data = Volumes(cache, online=online, m7=local)
    data.keys = {
        "m7": f"{name}/representations/predictions/surfaces/{date}-surface-20260413222639-surface-m7-L0-th0.2.zarr"
    }
    data.shape = tuple(json.loads(data.read("m7", ".zarray"))["shape"])
    data.validate("m7")

    def read(q):
        if (q < 0).any() or (q >= np.array(data.shape[::-1]) - 1).any():
            raise Unsupported("outside native scan")
        return sample(data, "m7", q)

    return read, data


def enclosed(valid):
    labels, _ = ndi.label(~valid, np.ones((3, 3), bool))
    for k, box in enumerate(ndi.find_objects(labels), 1):
        if any(s.start == 0 or s.stop == n for s, n in zip(box, valid.shape)):
            continue
        yield box, labels[box] == k


def context(grid, valid, box, gap):
    """Select the widest intact local rim up to the three-cell test margin."""
    for pad in (3, 2):
        if any(s.start < pad or s.stop + pad > n for s, n in zip(box, valid.shape)):
            continue
        sub = tuple(slice(s.start - pad, s.stop + pad) for s in box)
        mask = np.pad(gap, pad)
        if (valid[sub] | mask).all():
            if mask.size > 16000 or mask.sum() > 4000:
                raise Unsupported("large gap")
            return sub, grid[sub].copy(), mask
    raise Unsupported("incomplete rim")


def check(p, m):
    """Check all horizontal and vertical edges and both triangles touching a fill."""
    q = p.astype(float)
    if (q[m] < 0).any() or (q[m, 2] <= 0).any():
        raise Unsupported("invalid location")
    spans = np.concatenate(
        [
            np.linalg.norm(np.diff(q, axis=i), axis=-1)[k]
            for i, k in enumerate([m[1:] | m[:-1], m[:, 1:] | m[:, :-1]])
        ]
    )
    touch = m[:-1, :-1] | m[1:, :-1] | m[:-1, 1:] | m[1:, 1:]
    a, b, c, d = [v[touch] for v in (q[:-1, :-1], q[:-1, 1:], q[1:, 1:], q[1:, :-1])]
    n1 = np.cross(b - a, c - a)
    n2 = np.cross(c - a, d - a)
    area = np.minimum(np.linalg.norm(n1, axis=-1), np.linalg.norm(n2, axis=-1))
    return dict(
        extreme_edges=int(((spans < 10) | (spans > 30)).sum()),
        shortest=float(spans.min()),
        longest=float(spans.max()),
        collapsed_or_reversed=int(((area < 40) | ((n1 * n2).sum(-1) <= 0)).sum()),
    )


def mend(xyz, valid, read, *, exclude=None, only=None):
    """Keep every observation fixed. Return proposals, new validity and review records."""
    revised = xyz.copy()
    keep = valid.copy()
    reports = []
    for i, (box, local) in enumerate(enclosed(valid), 1):
        if only is not None and i != only:
            continue
        r = dict(id=i, vertices=int(local.sum()), bounds=[[s.start, s.stop] for s in box])
        reports.append(r)
        try:
            if exclude is not None and exclude[box][local].any():
                raise Unsupported("explicit mask")
            sub, q, m = context(xyz, valid, box, local)
            plate = interpolate(q, m)
            try:
                p = propose(q, m, read)
            except ValueError as exc:
                if str(exc) != "No intensity signal in requested patch":
                    raise
                raise Unsupported("empty profiles") from exc
            r.update(check(p, m))
            r["control"] = check(plate, m)
            # Review the largest departure first. The displacement is not a probability.
            delta = np.linalg.norm(p[m].astype(float) - plate[m], axis=-1)
            j = int(delta.argmax())
            u, v = np.argwhere(m)[j] + np.array([s.start for s in sub])
            r.update(shift=float(delta[j]), row=int(u), col=int(v), xyz=p[m][j].tolist())
            if r["extreme_edges"] or r["collapsed_or_reversed"]:
                raise Unsupported("distorted grid")
            revised[sub][m] = p[m]
            keep[sub][m] = True
            r["status"] = "proposed"
        except Unsupported as exc:
            r["status"] = str(exc)
    if only is not None and not reports:
        raise ValueError("Unknown enclosed component")
    if not np.array_equal(revised[valid], xyz[valid]) or not keep[valid].all():
        raise ValueError("A known vertex changed")
    return revised, keep, reports


def growth_exclusions(src, known):
    """Protect both hidden stored points and erased cells with only a marker."""
    exclude = np.zeros(known.shape, dtype=bool)
    marker = Path(src) / "growth_exclusions.tif"
    if marker.exists() or marker.is_symlink():
        with tifffile.TiffFile(marker) as tif:
            if len(tif.pages) != 1:
                raise ValueError("Expected one growth exclusion plane")
            plane = tif.pages[0]
            if plane.dtype != np.uint8 or plane.shape != known.shape:
                raise ValueError("Expected one uint8 growth exclusion per grid vertex")
            exclude |= plane.asarray() != 0
        if np.any(exclude & known):
            raise ValueError("A visible vertex has a growth exclusion. Resolve the saved edit.")
    if (Path(src) / "mask.tif").is_file():
        values = [tifffile.imread(Path(src) / f"{axis}.tif") for axis in "xyz"]
        exclude |= (
            np.logical_and.reduce([np.isfinite(v) & (v >= 0) for v in values])
            & (values[2] > 0)
            & ~known
        )
    return exclude


def publish(dest, grid, ok, original, reports, scan, voxel_um=None, *, exclude=None):
    dest = Path(dest)
    if dest.exists() or dest.is_symlink():
        raise FileExistsError(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    if exclude is not None and (exclude.shape != ok.shape or np.any(exclude & ok)):
        raise ValueError("The candidate overlaps a growth exclusion or has a different grid")
    added = ok & ~original
    queue = sorted((r for r in reports if r["status"] == "proposed"), key=lambda r: -r["shift"])
    info = dict(
        scan=scan,
        observations=int(original.sum()),
        inferred=int(added.sum()),
        gaps=len(reports),
        proposed=len(queue),
        order=[r["id"] for r in queue],
        records=reports,
    )
    with TemporaryDirectory(dir=dest.parent) as tmp:
        result = Path(tmp) / "mend"
        result.mkdir()
        (result / "review.json").write_text(
            json.dumps(info, indent=2, allow_nan=False) + "\n", encoding="utf-8"
        )
        if queue:
            path = result / "candidate.tifxyz"
            write_tifxyz(
                path,
                grid,
                ok,
                pitch=(20.0, 20.0),
                voxel_um=voxel_um,
                metadata={
                    "scroll_layers": {
                        "acquisition": scan,
                        "role": "proposal",
                        "added": int(added.sum()),
                    }
                },
            )
            tifffile.imwrite(
                result / "inferred.tif",
                added.astype("u1") * 255,
                photometric="minisblack",
                metadata=None,
            )
            if exclude is not None and exclude.any():
                # write_tifxyz stores -1 for hidden vertices. Keep their edit
                # intent explicit for the next export, even after XYZ is gone.
                marker = path / "growth_exclusions.tif"
                tifffile.imwrite(
                    marker, exclude.astype("u1") * 255, photometric="minisblack", metadata=None
                )
                if not np.array_equal(growth_exclusions(path, ok), exclude):
                    raise ValueError("Growth exclusions changed during export")
            (result / "check.vcobj").write_text(
                json.dumps(markers(queue, 100), indent=2) + "\n", encoding="utf-8"
            )
            check, mask, _ = read_tifxyz(path)
            if not np.array_equal(mask, ok) or not np.array_equal(check[ok], grid[ok]):
                raise ValueError("Stored geometry does not match the proposal")
        if dest.exists() or dest.is_symlink():
            raise FileExistsError(dest)
        result.rename(dest)
    return info


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "surface", help="Input TIFXYZ directory, or 'example' for the pinned PHerc. 814 mesh"
    )
    parser.add_argument("output", type=Path, help="New directory outside the input surface")
    parser.add_argument("--scan", help="Example: PHerc0814-20250804134230")
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument(
        "--fetch", type=Path, metavar="CACHE", help="Read and cache public surface predictions"
    )
    group.add_argument("--offline", type=Path, metavar="CACHE", help="Use existing cache only")
    group.add_argument("--m7", type=Path, help="Complete native M7 Zarr containing 0/.zarray")
    parser.add_argument("--only", type=int, help="One enclosed component ID from review.json")
    args = parser.parse_args()
    cache = args.fetch or args.offline or args.m7
    online = args.fetch is not None
    if args.output.exists() or args.output.is_symlink():
        raise FileExistsError(args.output)
    if args.surface == "example":
        if args.scan or args.m7:
            parser.error("Use --fetch or --offline with the built-in example")
        scan = "PHerc0814-20250804134230"
        src = example(cache, online)
    else:
        if not args.scan:
            parser.error("Use --scan with the original acquisition")
        src = Path(args.surface)
        scan = args.scan
        if cache.resolve().is_relative_to(src.resolve()):
            parser.error("Keep the cache outside the surface")
    if args.output.resolve().is_relative_to(src.resolve()):
        parser.error("Choose an output outside the original surface")
    xyz, known, meta = read_tifxyz(src)
    if not np.allclose(meta["scale"], 0.05, rtol=0.0, atol=1.0e-7):
        parser.error("Only native pitch-20 surfaces are supported")
    if not known.any():
        parser.error("No observed vertices")
    exclude = growth_exclusions(src, known)
    read, data = reader(scan, cache, online, args.m7)
    p, m, records = mend(xyz, known, read, exclude=exclude, only=args.only)
    info = publish(args.output, p, m, known, records, scan, meta.get("voxel_size_um"), exclude=exclude)
    print(f"{info['proposed']} of {info['gaps']} gaps proposed, {info['inferred']} new vertices")
    print(f"Review {args.output / 'review.json'}")
    if info["proposed"]:
        print(f"Open {args.output / 'candidate.tifxyz'} with {args.output / 'check.vcobj'}")


if __name__ == "__main__":
    main()
