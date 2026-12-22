# SPDX-License-Identifier: MIT
"""Stream a full TIFXYZ to level-zero OME-Zarr using legacy CT sampling.

Geometric holes and edge pixels are flagged in support/. Every required CT
chunk must be present in local mode. Check support before using a new render.
"""
from pathlib import Path
import argparse, hashlib, json, tempfile
import numpy as np
from .render_compat import Source, mesh, surface, sample


def tile(src, xyz, scale, crop, depth, flip):
    x, y, w, h = crop
    p, n, ok = surface(xyz, scale, y, x, h, w, allow_holes=True)
    data = np.zeros((depth, h, w), "u1")
    if ok.any():
        im = sample(src, p[ok][:, None], n[ok][:, None], depth, flip)
        data[:, ok] = im[:, :, 0]
    return data, ok


def array(path, shape, chunks):
    path.mkdir()
    doc = dict(
        zarr_format=2,
        dtype="|u1",
        shape=shape,
        chunks=chunks,
        dimension_separator="/",
        fill_value=0,
        compressor=None,
        order="C",
        filters=None,
    )
    (path / ".zarray").write_text(json.dumps(doc))


def chunk(folder, i, j, v):
    # Zarr v2 edge chunks have the physical size of a full chunk.
    block = np.zeros((*v.shape[:-2], 128, 128), "u1")
    block[..., : v.shape[-2], : v.shape[-1]] = v
    target = folder / str(i) / str(j)
    target.parent.mkdir(exist_ok=True, parents=True)
    with target.open("xb") as f:
        f.write(block.tobytes())


def render(src, segment, output, pitch, *, crop=None, depth=28, flip=True, strict=False):
    if output.exists():
        raise FileExistsError(output)
    if not 1 <= depth <= 128 or not np.isfinite(pitch) or pitch <= 0:
        raise ValueError("Check pitch and depth")
    xyz, scale = mesh(segment)
    full = np.rint(np.asarray(xyz.shape[1::-1]) / float(scale)).astype(int)
    if crop is None:
        crop = [0, 0, int(full[0]), int(full[1])]
    x, y, width, height = crop
    if min(x, y) < 0 or min(width, height) < 1 or x + width > full[0] or y + height > full[1]:
        raise ValueError("Outside canvas")
    axes = [dict(name=k, type="space", unit="micrometer") for k in "zyx"]
    transforms = [
        dict(type="scale", scale=[pitch] * 3),
        dict(type="translation", translation=[0.0, pitch * y, pitch * x]),
    ]
    level = dict(path="0", coordinateTransformations=transforms)
    meta = dict(
        multiscales=[dict(version="0.4", axes=axes, datasets=[level], name="render")],
        canvas_size=[width, height],
        chunk_size=[depth, 128, 128],
        num_slices=depth,
        slice_step=1.0,
        source_group=0,
        note_axes_order="ZYX (slice, row, col)",
        flip_normals=flip,
        full_canvas_xy=full.tolist(),
        crop_xywh=crop,
        support_array="support",
        xyz_sha256=hashlib.sha256(xyz.tobytes()).hexdigest(),
    )
    count = 0
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        folder = Path(tmp) / "surface"
        folder.mkdir()
        (folder / ".zgroup").write_text(json.dumps(dict(zarr_format=2)))
        array(folder / "0", [depth, height, width], [depth, 128, 128])
        array(folder / "support", [height, width], [128, 128])
        for r in range(0, height, 128):
            for c in range(0, width, 128):
                box = (x + c, y + r, min(128, width - c), min(128, height - r))
                data, ok = tile(src, xyz, scale, box, depth, flip)
                if strict and not ok.all():
                    raise ValueError(f"Uncovered knots for {box}")
                if not ok.any():
                    continue
                count += int(ok.sum())
                chunk(folder / "0" / "0", r // 128, c // 128, data)
                chunk(folder / "support", r // 128, c // 128, ok)
        if count == 0:
            raise ValueError("No complete profile on the segment")
        meta["supported_pixels"] = count
        meta["native_blocks"] = len(src.hashes)
        meta["native_block_digest"] = hashlib.sha256(
            json.dumps(src.hashes, sort_keys=True).encode()
        ).hexdigest()
        (folder / ".zattrs").write_text(json.dumps(meta, allow_nan=False, indent=2))
        if output.exists():
            raise FileExistsError(output)
        folder.rename(output)
    return meta


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("volume", help="Local native CT level or Vesuvius Zarr URL")
    parser.add_argument("segment", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--pitch", type=float, required=True, help="Micrometers per native voxel")
    parser.add_argument("--crop", type=int, nargs=4, metavar=("X", "Y", "WIDTH", "HEIGHT"))
    parser.add_argument("--depth", type=int, default=28)
    parser.add_argument("--no-flip", action="store_true")
    parser.add_argument("--strict", action="store_true", help="Require complete geometric support")
    parser.add_argument("--cache", type=Path)
    parser.add_argument("--fetch", action="store_true")
    a = parser.parse_args()
    src = Source(a.volume, a.cache, a.fetch)
    meta = render(
        src, a.segment, a.output, a.pitch, crop=a.crop, depth=a.depth, flip=not a.no_flip, strict=a.strict
    )
    print(json.dumps(meta))


if __name__ == "__main__":
    main()
