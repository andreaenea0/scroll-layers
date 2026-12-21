"""Build the optional Linux VC3D surface writer and prepare a new local store."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile
import time
import urllib.request
import uuid
import numpy as np

VILLA = "f7756c758c450880389ca0e48acc0d3a95b43099"
CORE = "641f1f4df3eebc4d7da3b0f66c267434c0afc89e81a01ce0c78a7f9314a8bad7"
LOADER = "bda779ea9e9ad234f60315477d7cfd0bdde861cd8ddd9df8cdaf62f18c4cec14"
HEADERS = {
    "vc_object_store/objects/SurfaceCreate.hpp": "ae9309680647280e805eff12bfbcfabaae2d34673ab6243a6326ad863573efd0",
    "vc_object_store/objects/ObjectStore.hpp": "2545460b6f60d57d1bac50a51d9bed5eb2a64a3129c6616f828e4eac9d9a9a70",
    "vc_object_store/objects/SurfaceTileCache.hpp": "fd4ed85dc3506444ff51d5e8a2ce0c090de5eef415779929f2188e7c666831e9",
    "vc_object_store/objects/VolumeTransforms.hpp": "72cb63acab5d945f1037b6ba8161bae792afa4a38c8b6fc520a8c104ea1e472b",
    "vc_object_store/objects/Geometry.hpp": "3de3c93c14f539a3b1cbf6169bc2da27409aca79579003b2053df79c66bf18a6",
    "vc_object_store/objects/GeometryRegion.hpp": "ba707833a67f90f60208a4670463d80b6c2b46f1025ae63f79af89c636468258",
    "vc_reader/registrations.hpp": "d2a3493ae94e4e8ed2feb1aa7d3673c116eff5729b10aff818fdd57ac0814a83",
    "vc_reader/affine.hpp": "992b06791c3de19b8a45e91e40931fe5341ab5e2de0619b5b49270f13c318c3f",
    "nlohmann/json.hpp": "9bea4c8066ef4a1c206b2be5a36302f8926f7fdc6087af5d20b417d0cf103ea6",
}


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def libraries(app):
    app = Path(app).resolve(strict=True)
    lib = app.parent / "usr" / "lib"
    if (
        app.name != "AppRun"
        or digest(lib / "libvc_core.so") != CORE
        or digest(lib / "ld-linux-x86-64.so.2") != LOADER
    ):
        raise ValueError("Use the extracted Linux x86-64 VC3D f7756c7 build with this writer")
    return lib


def headers(root, fetch):
    for name, pin in HEADERS.items():
        path = root / name
        if not path.is_file() and fetch:
            project = name.split("/")[0]
            key = f"ScrollPrize/villa/{VILLA}/{project}/include/{name}"
            if project == "nlohmann":
                key = f"nlohmann/json/v3.11.3/single_include/{name}"
            for wait in (0, 3, 7, 15):
                if wait:
                    time.sleep(wait)
                try:
                    with urllib.request.urlopen(
                        "https://raw.githubusercontent.com/" + key, timeout=60
                    ) as f:
                        data = f.read(2_000_000)
                    if hashlib.sha256(data).hexdigest() != pin:
                        raise ValueError("Header mismatch " + name)
                    path.parent.mkdir(parents=True, exist_ok=True)
                    with path.open("xb") as h:
                        h.write(data)
                    break
                except OSError:
                    if wait == 15:
                        raise
        if digest(path) != pin:
            raise ValueError("Header mismatch " + name)


def compile_writer(cache, app, fetch=False):
    lib = libraries(app)
    writer = cache / "ink-store"
    if writer.exists():
        raise FileExistsError(writer)
    include = cache / "include"
    headers(include, fetch)
    # Link only against the public vc_core ABI. Its transitive dependencies
    # resolve against the matching runtime in the extracted AppImage.
    with tempfile.TemporaryDirectory(dir=cache) as tmp:
        output = Path(tmp) / "writer"
        subprocess.run(
            [
                "g++",
                "-std=c++20",
                "-O1",
                "-DNDEBUG",
                "-I" + str(include),
                str(Path(__file__).with_name("ink_store.cpp")),
                "-L" + str(lib),
                "-Wl,-rpath-link," + str(lib),
                "-Wl,--allow-shlib-undefined",
                "-lvc_core",
                "-o",
                str(output),
            ],
            check=True,
        )
        writer.hardlink_to(output)
    return writer


def grids(review, folder, peak):
    """Translate only grids from the same raw crop into the viewer frame."""
    from .ink_trace import read_box, trace

    if peak is not None:
        raw, _, seed = read_box(review, peak=peak)
        yield "Ink peak " + str(peak), trace(raw, seed)
        return
    import tifffile, zarr

    cube = zarr.open_group(str(review / "cube.ome.zarr"), mode="r")
    info = cube.attrs["scroll_layers"]
    start = np.array(info["origin_zyx"])
    report = json.loads((folder / "candidates.json").read_bytes())
    raw = np.ascontiguousarray(cube["0"][0], dtype=np.uint8)
    if (
        report["origin_zyx"] != start.tolist()
        or report.get("raw_sha256") != hashlib.sha256(raw).hexdigest()
    ):
        raise ValueError("Use Ink Hunt grids exported from the same CT cube and origin")
    for number, row in enumerate(report["proposals"], 1):
        if row["file"] is None:
            continue
        name = f"rank-{number:02d}.tifxyz"
        if row["file"] != name or row["rank"] != number or number > 20:
            raise ValueError("Check grid rank")
        xyz = np.stack([tifffile.imread(folder / name / (k + ".tif")) for k in "zyx"], -1)
        if xyz.ndim != 3 or xyz.shape[2] != 3 or list(xyz.shape[:2]) != row["shape"]:
            raise ValueError("Check grid shape")
        ok = (xyz >= 0).all(-1)
        if ok.sum() != row["vertices"] or not np.all(xyz[~ok] == -1):
            raise ValueError("Check mask")
        yield f"Ink rank {number:02d}", np.where(ok[..., None], xyz - start, np.nan)


def create(review, base, app, writer, folder=None, peak=None):
    """Build only a fresh project store. Never open an existing one for edits."""
    lib = libraries(app)
    store = base.parent / "surfaces.vcobj"
    if store.exists():
        raise FileExistsError(store)
    vol = str(uuid.uuid4())
    meta = dict(
        uuid=vol,
        name="CT review",
        type="vol",
        format="zarr",
        width=256,
        height=256,
        slices=256,
        voxelsize=json.loads((base.parent / "coordinates.json").read_bytes())["voxel_um"],
        min=0,
        max=255,
    )
    meshes = []
    entries = []
    for name, m in grids(review, folder, peak):
        if not np.isfinite(m).all(-1).any():
            continue
        xyz = np.where(np.isfinite(m), m, -1)[..., ::-1].astype("<f4")
        meshes.append(xyz.tobytes())
        entries.append(
            dict(volume=vol, uuid=str(uuid.uuid4()), name=name, rows=m.shape[0], cols=m.shape[1])
        )
    if not entries:
        raise ValueError("No complete grid in these proposals")
    with (base / "meta.json").open("x") as f:
        json.dump(meta, f)
    payload = (json.dumps(entries) + "\n").encode() + b"".join(meshes)
    cmd = [lib / "ld-linux-x86-64.so.2", "--library-path", lib, writer.resolve(strict=True), store]
    subprocess.run(cmd, input=payload, check=True, stdout=subprocess.PIPE, timeout=45)
    return store, [s["uuid"] for s in entries]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "cache", type=Path, help="Directory for pinned headers and new ink-store binary"
    )
    parser.add_argument(
        "--appimage", type=Path, required=True, help="Extracted squashfs-root/AppRun"
    )
    parser.add_argument(
        "--fetch", action="store_true", help="Fetch missing Villa and nlohmann/json headers"
    )
    args = parser.parse_args()
    print(compile_writer(args.cache.resolve(), args.appimage, args.fetch))


if __name__ == "__main__":
    main()
