"""Trace one wall of an X542 gap using two public CTs, without prior surfaces."""

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy import ndimage as ndi

from scroll_layers.review import markers
from scroll_layers.tifxyz import read_tifxyz, write_tifxyz

from .wall import Settings, build
from .x542_scan import OFFSET, Frame, analysis_axes, digest, paired

SEED = (-150.0, 0.0, 9845.0)


def review_indices(p, location, which):
    """Mark the seed, tangential extremes, steepest edge and largest disagreement."""
    _, t, r = location.T
    i, j = p.graph.nonzero()
    dr = np.abs(r[i] - r[j])
    picks = [
        ("seed", p.origin),
        ("first column", t.argmin()),
        ("last column", t.argmax()),
        ("steepest step", i[dr.argmax()]),
        ("largest disagreement", p.separation[:, which].argmax()),
    ]
    return list({int(i): note for note, i in reversed(picks)}.items())[::-1]


def export(dest, frame, patch, side, seed, settings, erosions, info):
    dest = Path(dest)
    if dest.exists() or dest.is_symlink():
        raise FileExistsError(dest)
    axes = analysis_axes()
    coords = patch.position(axes, side)
    sel = tuple(patch.cells.T)
    ok = np.zeros((len(axes[0]), len(axes[1])), bool)
    ok[sel] = True
    quads = ok[1:, 1:] & ok[:-1, 1:] & ok[1:, :-1] & ok[:-1, :-1]
    labels, n = ndi.label(quads)
    sizes = np.bincount(labels.ravel())[1:]
    which = int(side == "high")
    checks = review_indices(patch, coords, which)
    i, j = patch.graph.nonzero()
    record = {
        "role": "Review only. A void boundary can pass between touching sheets.",
        "case": "PHerc. 139 / X542",
        "seed_ztr_um": list(seed),
        "seed_offset_um": patch.seed_distance,
        "side": side,
        "settings": vars(settings),
        "erosions": erosions,
        "vertices": len(coords),
        "edges": len(i),
        "quads": int(quads.sum()),
        "quad_components": int(n),
        "largest_component": int(sizes.max()),
        "max_edge_delta_um": float(abs(coords[i, 2] - coords[j, 2]).max()),
        "scan_disagreement_um_p50_p90_max": np.percentile(
            patch.separation[:, which], [50, 90, 100]
        ).tolist(),
        "ct": info,
        "january_shift_um": OFFSET.tolist(),
        "outputs": {},
    }
    dest.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=dest.parent) as tmp:
        stage = Path(tmp) / "result"
        stage.mkdir()
        for scan, pitch, points in [
            ("20260102150214", 2.399, frame.january(*(coords + OFFSET).T)),
            ("20260413113053", 1.129, frame.april(*coords.T)),
        ]:
            folder = stage / scan
            folder.mkdir()
            g = np.full((*ok.shape, 3), -1.0, np.float32)
            g[sel] = points
            meta = write_tifxyz(
                folder / "wall.tifxyz",
                g,
                ok,
                pitch=(5.0 / pitch,) * 2,
                voxel_um=pitch,
                metadata={
                    "scroll_layers": {
                        "acquisition": scan,
                        "role": "gap wall for review",
                        "side": side,
                    }
                },
            )
            read, valid, _ = read_tifxyz(folder / "wall.tifxyz")
            if not np.array_equal(valid, ok) or not np.array_equal(g, read):
                raise ValueError("Coordinate mismatch")
            queue = [{"xyz": g[tuple(patch.cells[u])].tolist(), "note": note} for u, note in checks]
            (folder / "check.vcobj").write_text(
                json.dumps(markers(queue, 100), indent=2) + "\n", encoding="utf-8"
            )
            record["outputs"][scan] = {
                "area_mm2": 100.0 * meta["area_cm2"],
                "xyz_sha256": digest(g.astype("<f4")),
                "checks": queue,
            }
        (stage / "review.json").write_text(
            json.dumps(record, allow_nan=False, indent=2) + "\n", encoding="utf-8"
        )
        if dest.exists() or dest.is_symlink():
            raise FileExistsError(dest)
        stage.rename(dest)
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path, help="New review directory")
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument(
        "--fetch", type=Path, metavar="CACHE", help="Fetch and cache missing public CT blocks"
    )
    group.add_argument("--offline", type=Path, metavar="CACHE", help="Read existing blocks only")
    parser.add_argument(
        "--seed",
        type=float,
        nargs=3,
        metavar=("Z", "T", "R"),
        default=SEED,
        help="Point inside the void, in local micrometers",
    )
    parser.add_argument("--side", choices=("low", "high"), default="high")
    parser.add_argument(
        "--threshold", type=float, default=60.0, help="Upper cutoff for low attenuation voxels"
    )
    parser.add_argument("--erosions", type=int, choices=range(1, 13), default=3)
    args = parser.parse_args()
    cache = args.fetch or args.offline
    online = args.fetch is not None
    if args.out.exists() or args.out.is_symlink():
        raise FileExistsError(args.out)
    if cache.resolve().is_relative_to(args.out.resolve()):
        parser.error("Place the cache outside the output directory")
    if not 0.0 < args.threshold < 255.0:
        parser.error("Choose a threshold strictly between 0 and 255")
    settings = Settings(thresholds=(args.threshold,) * 2)
    frame = Frame(cache, online)
    print("Reading CT. The first run uses about 2.87 GB of public blocks.", flush=True)
    a, b, info = paired(cache, online, frame)
    graph = build(analysis_axes(), a, b, settings)
    patch = graph.grow(args.seed, args.erosions)
    record = export(args.out, frame, patch, args.side, args.seed, settings, args.erosions, info)
    print(
        f"{record['vertices']} vertices and {record['quads']} complete quads. Inspect both scans before editing."
    )
    print(args.out / "review.json")


if __name__ == "__main__":
    main()
