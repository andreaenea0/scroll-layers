"""Run the atlas-phase-unwrap network over a box of a scan and save the tiles that recto.axisfree reads.

Needs torch and atlas-phase-unwrap (see README.md). The network looks at cubes of 144 voxels every 112. A large box is
cut into tiles that share 32 voxels. Tiles already in the folder are kept, so a stopped run goes on with the same
command. The box counts voxels of the chosen level, and the tiles remember the scale of that level.
"""

import argparse
import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np

CUBE, STRIDE = 144, 112
EMPTY = 0.02  # skip cubes with a smaller share of voxels inside the scan
SIDE, SHARED = CUBE + 4 * STRIDE, 32  # longest side of a tile, and what two neighbours share


def starts(n):
    out = list(range(0, n - CUBE + 1, STRIDE))
    return out if out[-1] == n - CUBE else [*out, n - CUBE]


def pyramid_scale(full, level):
    """How many voxels of level zero lie along one voxel of a coarser level, from the two shapes."""
    scale = max(1, round(full[0] / level[0]))
    if any(abs(f / scale - n) >= 1 for f, n in zip(full, level, strict=True)):
        raise SystemExit(f"Cannot tell the scale of a level of shape {tuple(level)} under {tuple(full)}")
    return scale


def tiles(low, high):
    """Corners of the tiles that cover a box."""
    sides = []
    for a, b in zip(low, high, strict=True):
        cut = [(a, min(a + SIDE, b))]
        while cut[-1][1] < b:
            start = min(cut[-1][1] - SHARED, b - CUBE)
            cut.append((start, min(start + SIDE, b)))
        sides.append(cut)
    for part in itertools.product(*sides):
        yield tuple(int(p[0]) for p in part), tuple(int(p[1]) for p in part)


def shrink(ct, f=4):
    """CT averaged over f x f x f voxels."""
    ct = np.pad(ct, [(0, -n % f) for n in ct.shape], mode="edge")
    a, b, c = (n // f for n in ct.shape)
    return ct.reshape(a, f, b, f, c, f).mean((1, 3, 5)).round().astype(np.uint8)


def short_floats():
    """Whether this processor computes in bfloat16. Those that only imitate it are faster in float32."""
    try:
        flags = Path("/proc/cpuinfo").read_text().split()
    except OSError:
        return False
    return "amx_bf16" in flags or "avx512_bf16" in flags


def predict(model, ct, device):
    """Crest and signed distance as uint8, blended with squared sine windows."""
    import torch

    window = np.sin(np.pi * (np.arange(CUBE) + 0.5) / CUBE) ** 2
    window = np.maximum(window, 1e-3).astype(np.float32)
    window = window[:, None, None] * window[:, None] * window
    crest, recto, total = (np.zeros(ct.shape, np.float32) for _ in range(3))
    if device == "cpu":
        kind = torch.bfloat16 if short_floats() else None
    else:
        kind = torch.bfloat16 if torch.cuda.is_bf16_supported() else torch.float16
    corners = list(itertools.product(*map(starts, ct.shape)))
    for i, corner in enumerate(corners, 1):
        print(f"cube {i} of {len(corners)}", end="\r", file=sys.stderr, flush=True)
        cube = tuple(slice(a, a + CUBE) for a in corner)
        if (ct[cube][::4, ::4, ::4] > 0).mean() < EMPTY:
            continue
        x = torch.from_numpy(ct[cube].astype(np.float32))[None, None].to(device)
        with torch.inference_mode(), torch.autocast(device, dtype=kind, enabled=kind is not None):
            out = model(x)
        crest[cube] += out["recto_crest_logit"].float().sigmoid()[0, 0].cpu().numpy() * window
        recto[cube] += out["s_recto"].float()[0, 0].cpu().numpy() * window
        total[cube] += window
    out = np.zeros(ct.shape, np.uint8), np.full(ct.shape, 128, np.uint8)
    for z in range(len(ct)):  # slice by slice to save memory
        seen, weight = total[z] > 0, np.maximum(total[z], 1e-5)
        out[0][z] = (crest[z] / weight * 255).round().clip(0, 255)
        distance = ((recto[z] / weight * 25).round() + 128).clip(0, 255)
        out[1][z] = np.where(seen & (out[0][z] >= 8), distance, 128)  # only used on the sheet
    return out


def main():
    a = argparse.ArgumentParser(prog="python -m recto.axisfree.atlas_field", description=__doc__)
    a.add_argument("out", type=Path, help="folder for the .npz tiles")
    a.add_argument("--volume", required=True, help="OME-Zarr scan, https, s3 or local")
    a.add_argument("--level", default="0", help="pyramid level with voxels near 9.4 um (default 0)")
    a.add_argument("--box", type=int, nargs=6, required=True, metavar=("Z0", "Y0", "X0", "Z1", "Y1", "X1"))
    a.add_argument("--device", help="cuda or cpu (default: cuda if present)")
    a = a.parse_args()
    low, high = np.array(a.box[:3]), np.array(a.box[3:])
    if (high - low < CUBE).any():
        raise SystemExit(f"Every side of the box must be at least {CUBE} voxels")
    a.out.mkdir(parents=True, exist_ok=True)
    source, asked = a.out / "source.json", {"volume": a.volume, "level": a.level, "box": a.box}
    known = json.loads(source.read_text()) if source.exists() else None
    if known != asked and (known or any(a.out.glob("z*_y*_x*.npz"))):
        raise SystemExit(f"{a.out} holds tiles of another or an unknown box or scan ({source}). Choose another folder.")
    source.write_text(json.dumps(asked))
    todo = [(lo, hi, a.out / "z{:05d}_y{:05d}_x{:05d}.npz".format(*lo)) for lo, hi in tiles(low, high)]
    todo = [t for t in todo if not t[2].exists()]

    import torch
    from atlas_phase_unwrap.model import AtlasPhaseField1x
    from atlas_phase_unwrap.zarr_io import open_volume

    device = a.device or ("cuda" if torch.cuda.is_available() else "cpu")
    volume = open_volume(a.volume, level=a.level)
    scale = 1 if a.level == "0" else pyramid_scale(open_volume(a.volume, level="0").shape, volume.shape)
    model = AtlasPhaseField1x.from_pretrained(device=device).eval()
    for i, (lo, hi, path) in enumerate(todo, 1):
        start = time.time()
        ct = np.asarray(volume.read_bbox((*lo, *hi)))
        if ct.dtype != np.uint8:
            raise SystemExit(f"Expected a uint8 scan, got {ct.dtype}")
        crest, recto = predict(model, ct, device)
        part = path.with_suffix(".part")
        with part.open("wb") as f:
            np.savez_compressed(f, origin_zyx=np.array(lo), scale=scale, crest=crest, s_recto=recto, ct4=shrink(ct))
        part.rename(path)
        print(f"{i} of {len(todo)}: {path}, {time.time() - start:.0f} s on {device}", flush=True)


if __name__ == "__main__":
    main()
