"""Run a matched PHerc. 139 test using exactly the same 192-slice M7 box as HerculeX Trace."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from recto.stack.atlas_eval import patches
from recto.stack.input import Scan

from .data import read_xyz
from .fan_test import assess
from .polar import directions, kernel
from .regional_scan import meshes
from .solver import area_map, faces, frame, incident, inside
from .sweep import (
    CENTER,
    LEFT,
    RIGHT,
    WIDTH,
    clusters,
    compile_sweep,
    estimate,
    pieces,
    read,
    write,
)
from .unroll import xyz

BOX_SHA = "a47f0c41daecd03de66cceb77d4c8d957f1fab89499f8374c0ce1d1cd8b14622"
Z = 4992
MIN = 1000


def project_box(a):
    if a.shape != (192, 3456, 3456) or a.dtype != np.uint8 or not a.flags.c_contiguous:
        raise ValueError("Check input box")
    size = a.shape[-1]
    normal = directions(WIDTH)
    r = np.arange(LEFT, RIGHT + 1)
    xy = (np.asarray(CENTER) + normal[:, None, :] * r[None, :, None]).reshape(-1, 2)
    lo = np.floor(xy).astype("i4")
    frac = (xy - lo).astype("f4")
    lo -= np.array([1372, 1722], dtype="i4")
    ids = np.flatnonzero(((lo >= 0) & (lo < size - 1)).all(1))
    lin = lo[:, 0] + size * lo[:, 1]
    ids = ids[np.argsort(lin[ids], kind="stable")].astype("i4")
    frac = np.ascontiguousarray(frac[ids], "f4")
    lin = np.ascontiguousarray(lin[ids], "i4")
    del xy, lo
    out = np.zeros((96, WIDTH, len(r)), dtype=np.uint8)
    for i in range(0, 96, 6):
        block = np.ascontiguousarray(a[2 * i : 2 * i + 12 : 2])
        result = kernel().project(
            len(ids),
            len(block),
            size,
            WIDTH * len(r),
            ids.ctypes.data,
            lin.ctypes.data,
            frac.ctypes.data,
            block.ctypes.data,
            out[i].ctypes.data,
        )
        if result:
            raise ValueError("Projection failed")
    return out


def run_box(file, root):
    a = np.load(file, mmap_mode="r", allow_pickle=False)
    if hashlib.sha256(a).hexdigest() != BOX_SHA:
        raise ValueError("Check pilot.npy")
    x = project_box(a)
    del a
    prior = estimate(x)
    n, ptr, data = clusters(x, prior)
    del x
    table = write(root, Z, 96, ptr, data, prior)
    result = dict(
        z=Z,
        input_sha256=BOX_SHA,
        graph_nodes=n,
        retained=len(data),
        graphs=len(ptr) - 1,
        count=len(table),
        cells=sum(a["cells"] for a in table),
        vertices=sum(a["vertices"] for a in table),
        area=sum(a["area"] for a in table),
        items=table,
    )
    (root / f"slab{Z:05d}.json").write_text(json.dumps(result, allow_nan=False) + "\n")
    del result["items"]
    return result


def region(q):
    x, y, z = np.moveaxis(q, -1, 0)
    r = np.hypot(x - 3100, y - 3450)
    return (
        (abs(x - 3100) < 1720)
        & (abs(y - 3450) < 1720)
        & (z >= 5000)
        & (z < 5176)
        & (r > 251)
        & (r < 2309)
    )


def refs(v, atlas):
    for k, (q, _) in enumerate(meshes(v), 23):
        yield (f"w{k:03d}" if k < 60 else "title"), q
    for part, index, meta, q in patches(atlas, v, v.online):
        if not meta["scan"].endswith(v.keys["raw"] + "/0"):
            raise ValueError("Check acquisition")
        yield f"atlas-{part}-{index}", q


def targets(v, atlas):
    t = {}
    for key, q in refs(v, atlas):
        active = inside(q) & incident(faces(q)) & region(q)
        if active.sum() < MIN:
            continue
        n = frame(q, inside(q), 0.68)
        keep = active & (np.linalg.norm(n, axis=-1) > 0.99)
        if keep.sum() >= MIN:
            t[key] = (q[keep].astype(float), n[keep])
    return t


def grid(name, root):
    if name.startswith("piece-"):
        return read_xyz(root / name).astype("f4")
    i = int(name.split("-")[1])
    rec = json.loads((root / f"slab{Z:05d}.json").read_text())["items"][i]
    x = read(root / f"z{Z:05d}" / f"{i:04d}.blosc", rec)
    return xyz(x, Z + 2 * rec["row"], rec["start"], np.asarray(CENTER), 0, len(x))


def ordered(root, trace):
    if trace:
        result = []
        for f in sorted(root.glob("piece-*/quality.npy")):
            q = read_xyz(f.parent)
            result.append((f.parent.name, float(area_map(q).sum())))
        if len(result) != 329:
            raise ValueError("Check Trace exports")
    else:
        result = [(f"sweep-{i:04d}", info["area"]) for i, info, _ in pieces(root, Z)]
    return sorted(result, key=lambda t: (-t[1], t[0]))


def run(target, root, trace, limit):
    ranking = ordered(root, trace)
    files = ranking if not limit else ranking[:limit]
    nr = sum(not k.startswith("atlas-") for k in target)
    report = assess(target, ((name, grid(name, root)) for name, _ in files), registered=nr)
    report["areas"] = dict(files)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--pilot", type=Path, required=True)
    parser.add_argument("--trace", type=Path, help="Directory with the 329 exported pieces")
    parser.add_argument("--build", action="store_true")
    parser.add_argument("--fetch", type=Path)
    parser.add_argument("--atlas", type=Path)
    args = parser.parse_args()
    if args.trace and (not args.fetch or not args.atlas):
        parser.error("Provide --fetch and --atlas for scoring")
    if args.build:
        compile_sweep()
    args.out.mkdir(parents=True)
    info = run_box(args.pilot, args.out)
    print(json.dumps(info), flush=True)
    if args.trace:
        target = targets(Scan(139, args.fetch, online=True), args.atlas)
        for tag, path, trace in [("sweep", args.out, False), ("trace", args.trace, True)]:
            for n in (0, 80):
                report = run(target, path, trace, n)
                (args.out / f"{tag}-{n or 'all'}.json").write_text(
                    json.dumps(report, indent=2, allow_nan=False) + "\n"
                )
                print(tag, n, json.dumps(report["summary"]), flush=True)


if __name__ == "__main__":
    main()
