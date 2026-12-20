"""One fixed PHerc0211 guide interpolation and VC3D comparison on native CT."""

import argparse
import hashlib
from itertools import product
import json
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.interpolate import CubicSpline

from bench.metric import _Surface, _faces, _normal
from scroll_layers._geometry import quadrilaterals, regular_faces
from scroll_layers.tifxyz import read_tifxyz, write_tifxyz
from scroll_layers.volume import PublicScan, _request, _write


ROOT = "https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0211/"
VOLUME = ROOT + "volumes/20250821151803-9.362um-1.2m-113keV-masked.zarr/0/"
MESH = "20261028201525-on-20250821151803-9.362um.tifxyz"
REFERENCE = ROOT + "segments/20261028201525-crop1711-lines123-v9/mesh/" + MESH + "/"
HASHES = json.loads(Path(__file__).with_name("sha256.json").read_bytes())
ROWS = [58, 70]
COLS = list(range(124, 149, 3))
VOXEL = 9.362
ORIGIN = np.array([3072, 3840, 8576])  # XYZ, native voxels
SHAPE = np.array([640, 384, 768])      # ZYX, native voxels


def verify(data, expected, label):
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError(f"SHA-256 mismatch for {label}")


def read_grid(path, shape):
    xyz, ok, meta = read_tifxyz(path)
    if ok.shape != shape or not np.allclose(meta["scale"], [.05, .05]):
        raise ValueError(f"Expected shape {shape} and pitch 20 at {path.name}")
    return xyz, ok


def reference(cache, fetch):
    directory = cache / "reference" / "PHerc0211" / MESH
    for name in ("x.tif", "y.tif", "z.tif", "meta.json"):
        path = directory / name
        if not path.is_file() and not fetch:
            raise FileNotFoundError(f"Missing {path}. Use --fetch to populate the cache.")
        data = path.read_bytes() if path.is_file() else _request(REFERENCE + name, 2000000)
        verify(data, HASHES["reference"][name], name)
        if not path.is_file():
            _write(path, data)
    if (directory / "mask.tif").exists():
        raise ValueError("The reference must contain only the original, unmasked coordinates")
    return directory


def prompts(mesh, out):
    xyz, valid = read_grid(mesh, (86, 300))
    indices = np.ix_(ROWS, COLS)
    if not valid[indices].all():
        raise ValueError("Incomplete anchor grid")
    anchors = xyz[indices].astype(float)
    record = dict(rows=ROWS, cols=COLS, xyz=anchors.tolist(), volume_url=VOLUME)
    (out / "small.json").write_text(json.dumps(record, indent=2) + "\n")

    curves = CubicSpline(COLS, anchors, axis=1, bc_type="natural")(np.arange(124, 149))
    guide = CubicSpline(ROWS, curves, axis=0, bc_type="natural")(np.arange(58, 71))
    guide = guide.astype("<f4")
    write_grid(out / "guide", guide)
    return guide


def write_grid(path, xyz):
    write_tifxyz(path, xyz, np.ones(xyz.shape[:2], bool), pitch=(20., 20.), voxel_um=VOXEL)


def crop(cache, fetch, work):
    """Build a dense, single-level OME-Zarr from the 90 verified native chunks."""
    scan = PublicScan(VOLUME, cache, fetch=fetch)
    if tuple(scan.shape) != (19416, 7948, 7948):
        raise ValueError("Unexpected PHerc0211 scan dimensions")
    level = work / "scan.ome.zarr" / "0"
    level.mkdir(parents=True)
    offsets = ORIGIN[::-1] // 128
    for local in product(*(range(n // 128) for n in SHAPE)):
        key = tuple(map(int, local + offsets))
        label = ".".join(map(str, key))
        scan._ensure(key)
        source = scan._path(key)
        verify(source.read_bytes(), HASHES["blocks"][label], label)
        (level / ".".join(map(str, local))).symlink_to(source.resolve())

    metadata = dict(zarr_format=2, shape=SHAPE.tolist(), chunks=[128]*3, dtype="|u1",
                    compressor=None, fill_value=0, order="C", filters=None, dimension_separator=".")
    axes = [dict(name=name, type="space", unit="micrometer") for name in "zyx"]
    transform = dict(type="scale", scale=[VOXEL]*3)
    dataset = dict(path="0", coordinateTransformations=[transform])
    spec = dict(version="0.4", name=level.parent.name, axes=axes, datasets=[dataset])
    (level / ".zarray").write_text(json.dumps(metadata))
    (level.parent / ".zgroup").write_text(json.dumps(dict(zarr_format=2)))
    (level.parent / ".zattrs").write_text(json.dumps(dict(multiscales=[spec])))


def check_app(app):
    app = app.resolve(strict=True)
    for name in ("AppRun", "vc_extend_edge", "vc_objrefine"):
        path = app if name == "AppRun" else app.parent / "usr" / "bin" / name
        verify(path.read_bytes(), HASHES["vc3d"][name], name)
    return app


def run_vc3d(app, work, guide):
    """Keep local coordinates and command output inside the temporary workspace."""
    env = dict(os.environ, HOME=str(work), TMPDIR=str(work), XDG_CACHE_HOME=str(work),
               XDG_CONFIG_HOME=str(work), XDG_DATA_HOME=str(work), MALLOC_ARENA_MAX="1",
               OMP_NUM_THREADS="1", OMP_THREAD_LIMIT="1", OPENBLAS_NUM_THREADS="1",
               MKL_NUM_THREADS="1", OPENCV_FOR_THREADS_NUM="1", CUDA_VISIBLE_DEVICES="")
    env.pop("ARGV0", None)

    def invoke(*args):
        process = subprocess.run([app, *args], env=env, cwd=work, capture_output=True,
                                 timeout=300, text=True)
        if process.returncode:
            raise RuntimeError(f"{args[0]} exited with code {process.returncode}")
        return process.stdout

    help_text = " ".join(invoke("vc_extend_edge", "--help").split())
    if "Use the CT volume" not in help_text or "structure tensor" not in help_text:
        raise ValueError("Cannot confirm support for CT as the normals volume")
    local = guide - ORIGIN
    write_grid(work / "control", local)
    write_grid(work / "upper", local[:2])
    write_grid(work / "lower", local[-2:])
    (work / "native.json").write_text('{"scale_group":0}\n')
    print("Running vc_objrefine", flush=True)
    invoke("vc_objrefine", "scan.ome.zarr", "control", "refine", "native.json")
    reports = {}
    for mode in ("projection", "streamline"):
        options = [] if mode == "projection" else ["--normal-step", "4", "--integrator", "midpoint"]
        for seed, side in (("upper", "down"), ("lower", "up")):
            name = f"{mode}_{side}"
            print("Running vc_extend_edge", name, flush=True)
            data = invoke("vc_extend_edge", "--input", seed, "--output", name,
                          "--normals-volume", "scan.ome.zarr", "--sides", side,
                          "--cells", "5", "--rounds", "2", "--threads", "1",
                          "--walk-mode", mode, "--json", *options)
            record = json.loads(data)
            if (record["grid_before"] != [2, 25] or record["grid_after"] != [12, 25]
                    or record["walk_mode"] != mode or len(record["steps"]) != 2):
                raise ValueError(f"Unexpected extension report for {name}")
            missing = sum(s["steps_without_normal"] for s in record["steps"])
            reports[name] = dict(added=record["added"], steps_without_normal=missing)
    return reports


def collect(work, guide, surface):
    def absolute(name, rows):
        x, ok = read_grid(work / name, (rows, 25))
        return np.where(ok[..., None], x + ORIGIN, -1.), ok

    full = np.ones(guide.shape[:2], bool)
    grids = {"guide": (guide, full, 0)}
    raw, mask = absolute("refine", 13)
    grids["vc_objrefine"] = raw, mask, 0
    pinned = raw.copy()
    pinned[[0, -1]] = guide[[0, -1]]
    grids["refine_pinned"] = pinned, mask, 0

    for mode in ("projection", "streamline"):
        for side in ("down", "up"):
            name = f"{mode}_{side}"
            x, ok = absolute(name, 12)
            down = side == "down"
            edge = slice(0, 2) if down else slice(-2, None)
            if not np.array_equal(x[edge], guide[edge]):
                raise ValueError(f"{name} changed its seed")
            # Leave the absent edge out of the raw surface. Only the controls
            # below join the known opposite guide to the last predicted row.
            grids[name + "_raw"] = x, ok, 0 if down else 1
            if down:
                x = np.concatenate((x, guide[-1:]))
                ok = np.concatenate((ok, full[-1:]))
            else:
                x = np.concatenate((guide[:1], x))
                ok = np.concatenate((full[:1], ok))
            grids[name + "_joined"] = x, ok, 0

        f, fm, _ = grids[mode + "_down_joined"]
        b, bm, _ = grids[mode + "_up_joined"]
        t = np.linspace(0., 1., 13)[:, None, None]
        grids[mode + "_blend"] = (1-t)*f + t*b, fm & bm, 0

    if surface:
        x, ok = read_grid(surface, (13, 25))
        if not np.array_equal(x[[0, -1], ::3], guide[[0, -1], ::3]):
            raise ValueError("Span surface must retain the 18 absolute XYZ anchors")
        grids["span"] = x, ok, 0
    return grids


def patches(x, faces):
    corners = _faces(x, *np.nonzero(faces))
    return _Surface(corners), _normal(corners, .5, .5)


def measure(target, x, ok, offset):
    cells = quadrilaterals(ok)
    ref, normals = target
    pred, vectors = patches(x, cells)
    d, cosine = pred.measure(ref.tree.data, normals)
    e, reverse_cosine = ref.measure(pred.tree.data, vectors)
    hit = (d <= 4) & (cosine >= .8)
    reverse = (e <= 4) & (reverse_cosine >= .8)
    far = e >= 8
    rows = np.nonzero(cells)[0] + offset
    middle = (rows >= 2) & (rows < 10)
    if ok.any():
        margin = np.minimum(x[ok] - ORIGIN, ORIGIN + SHAPE[::-1] - 1 - x[ok]).min()
        if margin <= 32:
            raise ValueError("Surface outside the safe interior of the CT crop")
    return dict(covered=int(hit.sum()), total=len(d), matched=int(reverse.sum()),
                distant=int(far.sum()), predicted=len(e), first_row=offset,
                nonregular=int((cells & ~regular_faces(x)).sum()),
                middle_covered=int(hit.reshape(12, 24)[2:10].sum()), middle_total=192,
                middle_matched=int(reverse[middle].sum()), middle_far=int(far[middle].sum()),
                middle_predicted=int(middle.sum()), sha256=hashlib.sha256(x.tobytes()).hexdigest())


def score(mesh, grids, reports, out):
    ref, valid = read_grid(mesh, (86, 300))
    region = np.s_[58:71, 124:149]
    if not valid[region].all() or not regular_faces(ref[region]).all():
        raise ValueError("Incomplete or irregular reference")
    target = patches(ref[region], quadrilaterals(valid[region]))
    scores, arrays = {}, {}
    print("method                          coverage    reverse     distant")
    for tag, (xyz, ok, offset) in grids.items():
        x = np.where(ok[..., None], xyz, -1.).astype("<f4")
        arrays[tag] = x
        row = scores[tag] = measure(target, x, ok, offset)
        print(f"{tag:30} {row['covered']:3}/288     {row['matched']:3}/{row['predicted']:<3} "
              f"    {row['distant']:3}")
    doc = dict(scores=scores, walks=reports)
    np.savez(out / "grids.npz", **arrays)
    (out / "report.json").write_text(json.dumps(doc, allow_nan=False, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True, help="new directory")
    parser.add_argument("--cache", type=Path, default=Path("cache"))
    parser.add_argument("--fetch", action="store_true", help="download missing public inputs")
    parser.add_argument("--apprun", type=Path, default=os.environ.get("VC3D_APPRUN"),
                        help="trusted extracted VC3D AppRun, defaults to VC3D_APPRUN")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--surface", type=Path, help="also score this absolute Span TIFXYZ")
    mode.add_argument("--prepare", action="store_true", help="verify inputs and write guides only")
    args = parser.parse_args()
    if not args.prepare:
        if not args.apprun:
            parser.error("Provide --apprun or set VC3D_APPRUN")
        app = check_app(args.apprun)
    if args.out.exists() or args.out.is_symlink():
        parser.error("--out must be a new directory")
    mesh = reference(args.cache, args.fetch)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=args.out.parent.resolve()) as tmp:
        work = Path(tmp)
        crop(args.cache, args.fetch, work)
        print("Verified four mesh files and 90 CT blocks")
        args.out.mkdir()
        guide = prompts(mesh, args.out)
        if args.prepare:
            return
        reports = run_vc3d(app, work, guide)
        grids = collect(work, guide, args.surface)
    score(mesh, grids, reports, args.out)


if __name__ == "__main__":
    main()
