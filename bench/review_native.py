"""Cross-check the published PHerc0211 package with the December 18 VC3D CLI."""
import argparse
from hashlib import sha256
from itertools import product
import json
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import numpy as np
from scipy.spatial import cKDTree
import tifffile

from scroll_layers._geometry import quadrilaterals
from scroll_layers.points import read_collections
from scroll_layers.tifxyz import read_tifxyz
from scroll_layers.volume import PublicScan
from .panels import Blocks
from .review_pack import FOLDER, NATIVE, ROOT, VOLUME, VOXEL

PACKET = "43927cf0777858e400c5157561e8a93054ef6f76f282c4a4c0052e2f3936c842"
BINS = {
    "AppRun": "11ca9b627d1f8783e37eed6073c7f63338b4ab95b4bb22c45850091684995c4e",
    "usr/bin/vc_render_tifxyz": "22cb85761539c6a8761e76749e19fffbda6de16f0b035908c607fe861e1a1cb1",
    "usr/bin/vc_tifxyz2obj": "620e6747310ae33db90e1304f51af77c52cc0c1f9ab1e25baf9e73e36c81d45c",
}


def check_mesh(native, root, target, points):
    obj = root/"surface.obj"
    subprocess.run([native, "vc_tifxyz2obj", target, obj, "--no-inpaint"], cwd=root,
                   check=True, timeout=120, stdout=subprocess.DEVNULL)
    rows = obj.read_text().splitlines()
    v = np.array([list(map(float, s.split()[1:4])) for s in rows if s.startswith("v ")])
    f = np.array([[int(t.split("/")[0])-1 for t in s.split()[1:]]
                  for s in rows if s.startswith("f ")])
    if len(v) != 15883 or f.shape != (30678, 3) or not np.array_equal(np.unique(f), np.arange(len(v))):
        raise ValueError("Unexpected OBJ vertex or face set")
    dist, which = cKDTree(points).query(v)
    if dist.max() >= 1e-5 or len(np.unique(which)) != len(points):
        raise ValueError("OBJ and TIFXYZ coordinates disagree")
    return dict(vertices=len(v), triangles=len(f), max_coordinate_distance=float(dist.max()))


def native_volume(root, scan, grid, rc):
    # Sparse, same origin. Include every chunk that can contribute to
    # trilinear sampling anywhere within each complete bilinear quad.
    folder = root/"measure.ome.zarr"
    level = folder/"0"
    level.mkdir(parents=True)
    rr, cc = rc
    q = grid[rr[:, None]+[0, 1, 1, 0], cc[:, None]+[0, 0, 1, 1]]
    low = np.floor((q.min(1)-1)/128).astype(int)
    high = np.floor((q.max(1)+1)/128).astype(int)
    keys = set()
    for a, b in zip(low, high):
        keys.update(product(*(range(i, j+1) for i, j in zip(a[::-1], b[::-1]))))
    if len(keys) != 469:
        raise ValueError("Unexpected chunk selection")
    for k in sorted(keys):
        scan._ensure(k)
        (level/".".join(map(str, k))).symlink_to(scan._path(k).resolve(strict=True))
    meta = dict(zarr_format=2, shape=list(scan.shape), chunks=[128]*3, dtype="|u1",
                compressor=None, fill_value=0, order="C", filters=None, dimension_separator=".")
    axes = [dict(name=t, type="space", unit="micrometer") for t in "zyx"]
    dataset = dict(path="0", coordinateTransformations=[dict(type="scale", scale=[VOXEL]*3)])
    group = dict(name=folder.name, version="0.4", axes=axes, datasets=[dataset])
    (level/".zarray").write_text(json.dumps(meta))
    (folder/".zgroup").write_text(json.dumps(dict(zarr_format=2)))
    (folder/".zattrs").write_text(json.dumps(dict(multiscales=[group])))
    return folder


def render(native, root, target, folder):
    out = root/"render"
    args = [native, "vc_render_tifxyz", "-v", folder, "-s", target, "-g", "0", "--scale", "1",
            "--num-slices", "1", "--slice-step", "1", "--surface-interpolation", "linear",
            "--pyramid", "0", "--voxel-size", str(VOXEL), "--voxel-unit", "micrometer",
            "--cache-gb", "1", "--tif-output", out]
    subprocess.run(args, cwd=root, env=dict(os.environ, OMP_NUM_THREADS="2"), check=True,
                   timeout=600, stdout=subprocess.DEVNULL)
    image = tifffile.imread(next(out.glob("*.tif*")))
    if image.shape != (1100, 5840) or image.dtype != np.uint8:
        raise ValueError("Unexpected native rendering format")
    return image


def compare(image, scan, grid, rc):
    """Match centers of the CLI's pixels against the project sampler."""
    reader = Blocks(scan, memory=False)
    rr, cc = rc
    rng = np.random.default_rng(20261220)
    pick = rng.choice(len(rr), 10000, replace=False)
    r, c = rr[pick], cc[pick]
    xs = rng.integers(1, 19, len(pick))
    ys = rng.integers(1, 19, len(pick))
    q = grid[r[:, None]+[0, 1, 1, 0], c[:, None]+[0, 0, 1, 1]]
    u = ((xs+.5)/20.)[:, None]
    v = ((ys+.5)/20.)[:, None]
    pos = (1-u)*((1-v)*q[:, 0]+v*q[:, 1])+u*((1-v)*q[:, 3]+v*q[:, 2])
    sample = np.empty(len(pick))
    for k in range(0, grid.shape[1], 40):
        reader.blocks.clear()
        group = (c >= k) & (c < k+40)
        sample[group] = reader.sample(pos[group])
    native = image[r*20+ys, c*20+xs]
    diff = np.abs(sample-native)
    corr = np.corrcoef(sample, native)[0, 1]
    if not (corr > .999 and diff.mean() < .3 and diff.max() < 1.):
        raise ValueError("Check volume, surface origin and sampling convention")
    return dict(n=len(native), raw_mae=float(diff.mean()), raw_max=float(diff.max()),
                correlation=float(corr), rounded_equal=int(np.sum(np.rint(sample) == native)),
                render_sha256=sha256(image.tobytes()).hexdigest())


def check(native, cache, archive, fetch):
    native = native.absolute()
    if native.name != "AppRun":
        raise ValueError("Pass the extracted VC3D AppRun")
    for file, digest in BINS.items():
        if sha256((native.parent/file).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Different VC3D build at {file}")
    if sha256(archive.read_bytes()).hexdigest() != PACKET:
        raise ValueError("Use the packet shipped with the repository")
    scan = PublicScan(VOLUME, cache, fetch=fetch)
    with TemporaryDirectory() as work:
        root = Path(work).resolve()
        with ZipFile(archive) as source:
            for file in NATIVE:
                source.extract(FOLDER+"/"+file, root)
            source.extract("inspect.json", root)
        target = root/FOLDER
        pts, ok, info = read_tifxyz(target)
        markers = read_collections(root/"inspect.json")[1]["points"]
        dist = cKDTree(pts[ok]).query([m["p"] for m in markers.values()])[0]
        if len(dist) != 5 or dist.any() or info["acquisition"] != VOLUME:
            raise ValueError("Unexpected inspection coordinates or CT")
        record = check_mesh(native, root, target, pts[ok])
        grid = pts.astype(float)
        rc = np.where(quadrilaterals(ok))
        folder = native_volume(root, scan, grid, rc)
        img = render(native, root, target, folder)
        record.update(compare(img, scan, grid, rc))
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--apprun", required=True, type=Path)
    parser.add_argument("--cache", required=True, type=Path)
    parser.add_argument("--archive", type=Path, default=ROOT/"examples/PHerc0211.zip")
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    print(json.dumps(check(args.apprun, args.cache, args.archive, args.fetch), indent=2))


if __name__ == "__main__":
    main()
