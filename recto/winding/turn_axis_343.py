# SPDX-License-Identifier: MIT
"""Fixed two-mark transfer test on PHerc. 343. Local input only.

Supply root/mesh/{x,y,z}.tif and root/raw/Z/Y/X (128**3 uncompressed uint8 per file).
The fit gets one rectangular CT window, two marks, one turn and 1,024 rays per turn.
All reference geometry except those marks is used for evaluation and study design.
"""
import argparse
import hashlib
from itertools import product
import json
from pathlib import Path
import sys
import time

import cv2
import numpy as np

from recto.winding import carry, folio, folio_211, folio_transfer, geodesic, turn_211
from recto.winding import turn_axis, turn_pair

VOLUME = "PHerc0343/volumes/20250521140437-8.640um-1.2m-116keV-masked.zarr/0"
MESH = (
    "PHerc0343/segments/20261007213123-concat_w047-w048_R5B2_z9500-11000/"
    "mesh/20261007213123-on-20250521140437-8.64um.tifxyz"
)
HASHES = {
    "x.tif": "7e61be9eaf18a4c77493051130ae0a37084e589de56a27f8f18382fb891f566b",
    "y.tif": "46724e4b18353ab5203a1fa363e1bcdb3ebe02b3a27d95393e932859a5b7e522",
    "z.tif": "3e2c49b79a1053918ac04e0d4d11888f94085ebeccfe3b93c8c044dba2f0250d",
}
BOX = (3840, 3328, 6144, 5248)
ZS = np.arange(10272, 10465, 4)
COLS = np.arange(328 * 5, 11 * 5 - 1, -1) / 5.0
CENTER = np.array([4944.0, 4352.0])  # Evaluation only.
CASES = (
    ("nominal", (24, 24)),
    ("low_to_high", (0, 48)),
    ("high_to_low", (48, 0)),
    ("interior", (12, 36)),
)
FLAGS = ("contact_pairs", "order_warnings", "opposing_triangles", "opposing_neighbors")
METHODS = {"turn_axis": turn_axis.fit, "turn_pair": turn_pair.fit}


def blocks():
    return product(range(80, 82), range(26, 41), range(30, 48))


class Raw:
    """Read full XY slabs in native coordinates from a complete rectangular cache."""

    shape = (17998, 8595, 8595)

    def __init__(self, path, expected=None):
        self.files = {k: path.joinpath(*map(str, k)) for k in blocks()}
        digest = hashlib.sha256()
        for file in self.files.values():
            if file.stat().st_size != 128**3:
                raise ValueError(f"Expected 128 cubed uncompressed bytes in {file}")
            digest.update(file.read_bytes())
        self.sha256 = digest.hexdigest()
        if expected is not None and self.sha256 != expected:
            raise ValueError("PHerc. 343 raw block digest mismatch")

    def __getitem__(self, key):
        z, y, x = key
        if (x.start, y.start, x.stop, y.stop) != BOX or any(s.step for s in key):
            raise ValueError("Expected the complete XY field of view")
        if not 10240 <= z.start < z.stop <= 10496:
            raise ValueError("Outside PHerc. 343 Z window")
        out = np.empty((z.stop - z.start, y.stop - y.start, x.stop - x.start), dtype="u1")
        for iz in range(z.start // 128, (z.stop - 1) // 128 + 1):
            lo = max(z.start, iz * 128)
            hi = min(z.stop, (iz + 1) * 128)
            for iy, ix in product(range(26, 41), range(30, 48)):
                data = np.fromfile(
                    self.files[iz, iy, ix], dtype="u1", count=(hi - lo) * 128**2,
                    offset=(lo - iz * 128) * 128**2,
                )
                j, i = iy * 128 - y.start, ix * 128 - x.start
                out[lo - z.start:hi - z.start, j:j + 128, i:i + 128] = data.reshape(-1, 128, 128)
        return out


def reference(folder):
    # Native Z decreases with source row. Decreasing column gives clockwise travel.
    mesh = np.stack([folio_211.checked(folder / k, h) for k, h in HASHES.items()], -1)[::-1]
    ref = np.stack([folio_211.section(mesh, z, COLS)[:, :2] for z in ZS])
    if ref.shape != (49, 1586, 2) or not np.isfinite(ref).all():
        raise ValueError("Expected one continuous reference strip")
    return ref


def inputs(ref, rows):
    z = ZS[list(rows)]
    marks = np.column_stack((ref[list(rows), [0, -1]], z))
    keep = (abs(ZS[:, None] - z) >= 40).all(axis=1)
    return marks, np.broadcast_to(keep[:, None], ref.shape[:2])


def design(ref):
    angles = np.unwrap(np.arctan2(*(ref - CENTER).transpose(2, 0, 1)[::-1]), axis=1)
    turns = (angles[:, -1] - angles[:, 0]) / (2 * np.pi)
    return dict(
        volume=VOLUME, mesh=MESH, mesh_sha256=HASHES,
        raw_block_count=len(list(blocks())), xy_box=BOX, z_start_end_step=[10272, 10464, 4],
        column_start_end_step=[328, 11, -0.2], scoring_center=CENTER.tolist(),
        reference_turn_range=[float(turns.min()), float(turns.max())], reference_samples=len(ref) * len(COLS),
        cases=[dict(case=name, mark_z=ZS[list(rows)].tolist(), eligible=int(inputs(ref, rows)[1].sum()))
               for name, rows in CASES],
    )


def measure(ref, grid, away):
    # Translate both curves so the unchanged quarter-turn scorer uses this study's center.
    delta = turn_211.CENTER - CENTER
    distances = np.stack([
        turn_211.correspondence(r + delta, g[:, :2].astype(float) + delta)[1]
        for r, g in zip(ref, grid, strict=True)
    ])
    return dict(
        all=folio_transfer.summary(distances, np.ones_like(away)),
        away=folio_transfer.summary(distances, away),
    )


def evaluate(window, velocity, charts, ref, rows, fit):
    marks, away = inputs(ref, rows)
    out = dict(n=int(away.sum()), hits=[0, 0, 0], status="failed")
    try:
        grid, info = fit(window, velocity, charts, marks, turns=1, rays=1024)
        flags = {k: info[k] for k in FLAGS}
        out.update(flags=flags, **{k: info[k] for k in (
            "side", "pitch", "center", "strength", "max_mark_error", "area_voxels2", "shape"
        )})
        out.update(measure(ref, grid, away))
        if any(flags.values()):
            out["status"] = "flagged"
        else:
            out.update(status="ok", hits=out["away"]["hits"])
    except ValueError as exc:
        out["failure"] = str(exc)
    return out


def summarize(rows, key):
    a = [r[key] for r in rows]
    n = sum(v["n"] for v in a)
    hits = [sum(v["hits"][k] for v in a) for k in range(3)]
    return dict(
        cases=len(a), eligible=n, hits=hits, rate_4=hits[1] / n,
        failed=sum(v["status"] == "failed" for v in a),
        flagged=sum(v["status"] == "flagged" for v in a),
        at_70=sum(100 * v["hits"][1] >= 70 * v["n"] for v in a),
        at_80=sum(100 * v["hits"][1] >= 80 * v["n"] for v in a),
    )


def replay(root, expected=None):
    ref = reference(root / "mesh")
    report = design(ref)
    raw = Raw(root / "raw", expected)
    report["raw_sha256"] = raw.sha256
    t = time.perf_counter()
    origin = np.asarray(BOX).reshape(2, 2).mean(0)
    window = folio.Window(raw, origin[None, None], ZS, BOX, slab=12)
    velocity = carry.motion(window)
    charts = geodesic.field(window, velocity, len(ZS) // 2)
    report["prepare_seconds"] = time.perf_counter() - t
    for (_, rows), entry in zip(CASES, report["cases"], strict=True):
        for name, fit in METHODS.items():
            t = time.perf_counter()
            result = evaluate(window, velocity, charts, ref, rows, fit)
            result["fit_and_score_seconds"] = time.perf_counter() - t
            entry[name] = result
            print(entry["case"], name, result["status"], result["hits"][1], "/", result["n"],
                  result.get("failure", ""), file=sys.stderr, flush=True)
    report["summary"] = {name: summarize(report["cases"], name) for name in METHODS}
    return report


def table(report):
    print("| Case | Mark Z | Eligible | Turn Axis | Turn Pair |")
    print("|---|---|---:|---:|---:|")
    for row in report["cases"]:
        cells = []
        for method in METHODS:
            result = row[method]
            n, h = result["n"], result["hits"][1]
            note = "" if result["status"] == "ok" else " " + result["status"]
            cells.append(f"{h:,} ({100 * h / n:.2f}%){note}")
        z = ", ".join(map(str, row["mark_z"]))
        print(f"| {row['case']} | {z} | {row['eligible']:,} | {' | '.join(cells)} |")
    print()
    print("| Method | Failed | Flagged | ≥70% | ≥80% | Hits within 4 / eligible |")
    print("|---|---:|---:|---:|---:|---:|")
    for method in METHODS:
        v = summarize(report["cases"], method)
        if v != report["summary"][method]:
            raise ValueError("Check saved totals")
        print(f"| {method} | {v['failed']} | {v['flagged']} | {v['at_70']} | {v['at_80']} | "
              f"{v['hits'][1]:,} / {v['eligible']:,} ({100 * v['rate_4']:.2f}%) |")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="Cache root or saved JSON report for --table")
    parser.add_argument("--expect-raw", help="SHA256 of 540 blocks concatenated in increasing Z,Y,X")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--geometry-only", action="store_true", help="Check mesh and score denominators")
    mode.add_argument("--table", action="store_true", help="Format a saved report as Markdown")
    args = parser.parse_args()
    cv2.setNumThreads(1)
    if args.table:
        table(json.loads(args.root.read_text()))
        return
    report = design(reference(args.root / "mesh")) if args.geometry_only else replay(args.root, args.expect_raw)
    print(json.dumps(report, allow_nan=False, indent=2))


if __name__ == "__main__":
    main()
