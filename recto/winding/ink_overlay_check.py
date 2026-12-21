"""Cross-check a sparse overlay using VC3D's official vc_render_tifxyz.

Use a synthetic, exactly flat XY sampling grid. This checks file layout and
voxel placement on a real overlay. It tests no papyrus reconstruction.
"""

import argparse
import json
import subprocess
import tempfile
import uuid
from pathlib import Path

import numpy as np
import tifffile
import zarr


def plane(folder, start):
    """Place pixel centers exactly at integer native voxels."""
    z, y, x = map(int, start)
    row, col = np.indices((289, 289), dtype="f4")
    xyz = np.stack([x + col - 16.5, y + row - 16.5, np.full_like(col, z + 128)], axis=-1)
    if xyz.min() <= 0:
        raise ValueError("Choose an interior cube")
    folder.mkdir()
    for i, axis in enumerate("xyz"):
        tifffile.imwrite(folder / f"{axis}.tif", xyz[..., i], photometric="minisblack")
    meta = dict(
        format="tifxyz",
        type="seg",
        scale=[1.0, 1.0],
        uuid=str(uuid.uuid4()),
        bbox=[xyz.min(axis=(0, 1)).tolist(), xyz.max(axis=(0, 1)).tolist()],
    )
    (folder / "meta.json").write_text(json.dumps(meta, indent=2))


def check(src, overlay, command):
    review = Path(src)
    overlay = Path(overlay).resolve()
    origin = np.asarray(json.loads((review / "summary.json").read_bytes())["origin_zyx"])
    a = zarr.open_array(str(overlay / "0"), mode="r")
    if np.any(origin < 20) or np.any(origin + 276 > np.asarray(a.shape)):
        raise ValueError("Choose an interior crop with a margin of 20 voxels")
    score = zarr.open_array(str(review / "cube.ome.zarr" / "0"), mode="r")[1]
    result = []
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp) / "plane.tifxyz"
        output = Path(tmp) / "render"
        plane(folder, origin)
        args = command + [
            "-v",
            str(overlay),
            "-s",
            str(folder),
            "-g",
            "0",
            "--scale",
            "1",
            "--num-slices",
            "11",
            "--slice-step",
            "29",
            "--surface-interpolation",
            "linear",
            "--flip-normals",
            "--pyramid",
            "0",
            "--cache-gb",
            "1",
            "--tif-output",
            str(output),
        ]
        subprocess.run(args, check=True)
        files = sorted(output.glob("*.tif*"), key=lambda f: int(f.stem))
        if len(files) != 11:
            raise ValueError("Expected 11 rendered slices")
        for i, file in enumerate(files):
            sl = tifffile.imread(file)
            if sl.dtype != np.uint8 or sl.ndim != 2 or min(sl.shape) < 288:
                raise ValueError("Check rendered image shape")
            observed = sl[:288, :288]
            target = np.zeros((288, 288), "u1")
            layer = 128 - 29 * (i - 5)
            if 0 <= layer < 256:
                target[16:272, 16:272] = (1 + np.rint(score[layer].astype("f8") * 254)).astype("u1")
            err = np.abs(observed.astype("i2") - target)
            result.append(
                [
                    layer,
                    observed.size,
                    int((err == 0).sum()),
                    int(err.max()),
                    float(err.mean()),
                    int(observed.max()),
                ]
            )
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("review", type=Path)
    parser.add_argument("overlay", type=Path)
    select = parser.add_mutually_exclusive_group(required=True)
    select.add_argument("--renderer", type=Path)
    select.add_argument("--appimage", type=Path, help="VC3D AppImage or its extracted AppRun")
    args = parser.parse_args()
    command = (
        [str(args.renderer.resolve())]
        if args.renderer
        else [str(args.appimage.resolve()), "vc_render_tifxyz"]
    )
    rows = check(args.review, args.overlay, command)
    summary = dict(
        rows=rows,
        tested=sum(r[1] for r in rows),
        identical=sum(r[2] for r in rows),
        max_error=max(r[3] for r in rows),
    )
    print(json.dumps(summary))
    if summary["max_error"] > 1 or summary["identical"] < 0.99 * summary["tested"]:
        raise ValueError("Check overlay geometry and sampling")


if __name__ == "__main__":
    main()
