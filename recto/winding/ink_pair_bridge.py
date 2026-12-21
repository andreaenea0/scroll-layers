"""Score a pinned MIT Bridge checkout against the Ink Cube paired-winding test.

Only the frozen reader is wrapped to give both methods the same CPU precision.
No changes to Bridge's geometry, rendering, scaling, masking or suppression.
"""

import argparse
import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np
import torch
from recto_stos.bridge_distill_3d import infer_multiaxis_poisson_crop_bridge_3d
from recto_stos.crop_recto_bridge import UmbilicusCurve
from scipy import ndimage as ndi

from recto.winding.ink_argus import model

from .disk_ct import volume
from .ink_1447 import pin
from .ink_argus import argus_checkpoint
from .ink_pairs import columns, inventory, queries, report
from .ink_tiles import blocks, readcube, tent

PIN = {
    "__init__.py": "d3e2872beeed234289e7641402d9df896feb38bcddc878da76ab6a3efb60591b",
    "bridge_distill_3d.py": "3d22b2b09df7a68e13f8892934c7808d9509846fa67b4c90e947d205daea6b13",
    "crop_recto_bridge.py": "1980258b7ac8d71aa4707d9e95ef799745757d1bb550e4f7ae7aa958ee6f9058",
    "eval_benchmark.py": "9581797b264353643ce98785e0457661728b3feda6d9ed81a7d7968a5906dd22",
    "infer_3d_crop.py": "99eff61642596d1ab89edc64c5976f0751b05697513a69b7d74ae214ebec9194",
    "streaming_volume_io.py": "e93d2231cb9905a26a05dd89a4acc3fb6eb743dcefd1b12a49c0e892d856be9e",
    "train_stos_9um.py": "78341fdefbb239886833d9ed6261c5a44325062861fd897fd156e9d4803f90ea",
}


def check():
    import recto_stos

    folder = Path(recto_stos.__file__).resolve().parent
    for name, digest in PIN.items():
        data = (folder / name).read_bytes().replace(b"\r\n", b"\n")
        if hashlib.sha256(data).hexdigest() != digest:
            raise ValueError(f"Check pinned baseline {name}")


class CPUArgus(torch.nn.Module):
    input_depth = 17
    total_stride = 32

    def __init__(self, weights, threads=2):
        super().__init__()
        self.net = model(weights, threads=threads)
        self.calls = 0

    def forward(self, x):
        self.calls += len(x)
        with torch.inference_mode(), torch.autocast(device_type="cpu", dtype=torch.bfloat16):
            return self.net(x).float()


def reference(raw, start, line, net, offsets=(0.0,)):
    """Run Bridge's public CPU estimator with a matched frozen reader."""
    with torch.no_grad():
        result = infer_multiaxis_poisson_crop_bridge_3d(
            raw,
            crop_origin_zyx=tuple(int(x) for x in start),
            voxel_um=8.640,
            umbilicus=UmbilicusCurve.from_zyx_points(line),
            reader_models=[net],
            foliation_step_vox=4.0,
            foliation_axes="auto",
            normal_nms_radius_vox=1.5,
            depth_offsets=offsets,
            leaf_batch_size=1,
            weight_25d=1.0,
            weight_3d=0.0,
            tta_flips=False,
            device="cpu",
        )
    return result.prob_dhw


def evaluate(v, line, weights, q, progress=None):
    net = CPUArgus(weights).eval()
    cubes = blocks(q)
    num = np.zeros(len(q))
    den = np.zeros(len(q))
    seconds = 0.0
    for i, (start, idx) in enumerate(cubes):
        begin = time.perf_counter()
        raw = readcube(v, start)
        pred = reference(raw, start, line, net)
        if not (np.isfinite(pred).all() and (pred >= 0).all() and (pred <= 1).all()):
            raise ValueError("Check reference predictions")
        local = q[idx] - start
        val = ndi.map_coordinates(pred, local.T, order=1, mode="nearest")
        blend = tent(local)
        num[idx] += blend * val
        den[idx] += blend
        seconds += time.perf_counter() - begin
        if progress:
            progress(i + 1, len(cubes))
        del pred, raw
    if not (den > 0).all():
        raise ValueError("Incomplete coverage")
    return (num / den).astype("f4"), dict(
        crops=len(cubes), reader_images=net.calls, wall_seconds=round(seconds, 2)
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--offline", type=Path)
    inputs.add_argument("--fetch", type=Path)
    parser.add_argument("--weights", type=Path, required=True)
    args = parser.parse_args()
    check()
    cache = args.fetch or args.offline
    online = bool(args.fetch)
    root = cache / "benchmark1447"
    pin(root, online)
    data = columns(root)
    result = inventory(data)
    weights = argus_checkpoint(args.weights, fetch=online)
    ct = volume("PHerc1447", "20250521151220", cache, online)
    line = np.array(json.loads((root / "umbilicus.json").read_bytes())["points_zyx"])

    def progress(i, total):
        if i % 5 == 0 or i == total:
            print(f"{i}/{total}", file=sys.stderr, flush=True)

    s, detail = evaluate(ct, line, weights, queries(data), progress=progress)
    result["inference"] = detail
    result.update(report(data, s.reshape(-1, 2, 7)))
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
