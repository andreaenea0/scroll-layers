"""Clearance after adding external proposals in the same PHerc. 139 scan frame."""

import argparse
import hashlib
import io
import json
import tarfile
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import tifffile
from PIL import Image

from recto.stack.exports import released
from recto.stack.input import Scan

from .clearance import build, catalog, cell_bound, distance, library, partition, summary
from .polar import directions
from .regional_scan import meshes
from .solver import faces

ARCHIVES = {
    "pherc0139_crown_seamless.tar.gz": "b72b6c2510df4dc31980cc6a27f9dad1598598ca71b63523743f2c17e88df762",
    "pherc0139_mega1_bottom.tar.gz": "103133094ce5dc29f15bafed8f6e8ffa51793b2dce7d308df35675b3c617e60d",
    "pherc0139_mega2_c3.tar.gz": "5a33474b0934fd12e9676c4590806d94e4dab2515cd7961f4af7a4b2b4833cd5",
}


def phase(root):
    for name, expected in ARCHIVES.items():
        src = root / name
        if hashlib.sha256(src.read_bytes()).hexdigest() != expected:
            raise ValueError(f"Check release archive {name}")
        with tarfile.open(src, "r:gz") as f:
            groups = {}
            for m in f:
                if (
                    m.isfile()
                    and m.name.endswith(("/x.tif", "/y.tif", "/z.tif", "/meta.json"))
                    and "/surfaces/" in m.name
                ):
                    p, k = m.name.rsplit("/", 1)
                    groups.setdefault(p, {})[k] = f.extractfile(m).read()
        for key in sorted(groups):
            group = groups[key]
            meta = json.loads(group["meta.json"])
            if meta["voxel_size_um"] != 9.362:
                raise ValueError(key)
            q = np.stack(
                [np.asarray(Image.open(io.BytesIO(group[w + ".tif"])), dtype="f4") for w in "xyz"],
                axis=-1,
            )
            if int(faces(q).sum()) != meta["quality_audit"]["valid_quads"]:
                raise ValueError(key)
            yield q


def trace(root):
    for f in sorted(root.glob("piece-*/quality.npy")):
        yield np.stack([tifffile.imread(f.parent / f"{k}.tif") for k in "xyz"], axis=-1)


def update(root, x, z0, start, ctr, d):
    fn = library()
    D = directions(4096)
    for row in range(0, len(x), 96):
        b = z0 + 2 * row
        y = x[row : row + 96]
        Q = np.load(root / f"tri-{b}.npy", allow_pickle=False)
        if not len(Q):
            continue
        i, j = np.where(y > 0)
        if not len(i):
            continue
        pos = np.column_stack([ctr + y[i, j, None] * 0.5 * D[(start + j) % 4096], b + i * 2])
        best = np.floor(distance(fn, pos, Q) * 1024).astype("u2")
        d[row + i, j] = np.minimum(d[row + i, j], best)


def run(v, chart, out, atlas, external, interleaf, hx, stages=False):
    with np.load(chart, allow_pickle=False) as row:
        x = row["radius2"]
        z0 = int(row["z0"])
        start = int(row["start"])
        ctr = row["ctr"]
    if x.ndim != 2 or len(x) % 96 or z0 % 192 or ctr.shape != (2,):
        raise ValueError("Check chart shape and frame")
    out.mkdir(parents=True)
    steps = range(z0, z0 + len(x) * 2, 192)
    d = np.where(x > 0, np.uint16(24 * 1024), np.uint16(0))
    sets = [
        ("registered", (q for q, _ in meshes(v)), 38),
        ("atlas", catalog(v, atlas), 1178),
        ("phase", phase(external), 1428),
        ("interleaf", (released(interleaf, v, a, b) for a, b in ((46, 47), (49, 51))), 2),
        ("trace", trace(hx), 329),
    ]
    metadata = dict(
        chart_sha256=hashlib.sha256(memoryview(x)).hexdigest(), datasets={}, cumulative={}
    )
    for key, source, expected in sets:
        with TemporaryDirectory(dir=out) as folder:
            root = Path(folder)
            count = partition(root, source, "tri", steps)
            if count != expected:
                raise ValueError(f"Check {key} inventory. Expected {expected}, found {count}.")
            update(root, x, z0, start, ctr, d)
        metadata["datasets"][key] = count
        if key in ("atlas", "trace") or stages:
            lower = cell_bound(x, d)
            metadata["cumulative"][key] = summary(x, lower, thresholds=(4, 8))
            if key == "trace":
                metadata["bound_sha256"] = hashlib.sha256(memoryview(lower)).hexdigest()
                np.save(out / "bound.npy", lower)
            del lower
        print(key, count, flush=True)
        (out / "report.json").write_text(
            json.dumps(metadata, indent=2, allow_nan=False) + "\n", encoding="utf-8"
        )
    return metadata


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("chart", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--fetch", type=Path, required=True, help="Public scan cache")
    parser.add_argument("--atlas", type=Path, required=True, help="ATLAS-15k cache")
    parser.add_argument(
        "--phase",
        type=Path,
        required=True,
        help="Folder with three Atlas Phase Unwrap v2.0.0 archives",
    )
    parser.add_argument("--interleaf", type=Path, required=True, help="Interleaf-Meshes.zip")
    parser.add_argument("--trace", type=Path, required=True, help="HerculeX Trace pilot folder")
    parser.add_argument("--build", action="store_true")
    parser.add_argument(
        "--stages", action="store_true", help="Include additional intermediate area counts"
    )
    args = parser.parse_args()
    if args.out.exists():
        parser.error("Use a fresh output directory")
    if args.build:
        build()
    v = Scan(139, args.fetch, online=True)
    result = run(
        v, args.chart, args.out, args.atlas, args.phase, args.interleaf, args.trace, args.stages
    )
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
