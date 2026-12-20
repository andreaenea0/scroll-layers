"""Recreate the registered inputs from the published meshes and upstream benchmark."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


def select_origins(valid, exclude, seed, count=6):
    """Sample at most six 120 x 160 strips without intersecting existing strips."""
    h, w = valid.shape
    if h < 224 or w < 224:
        return []
    bad = np.pad((~valid).astype(np.int64).cumsum(0).cumsum(1), ((1, 0), (1, 0)))
    # Require two extra valid rows/columns around the working strip.
    rows = np.arange(h - 223)[:, None] + 50
    cols = np.arange(w - 223)[None, :] + 10
    misses = (bad[rows+124, cols+164] - bad[rows, cols+164]
              - bad[rows+124, cols] + bad[rows, cols])
    allowed = misses == 0

    def remove(r, c):
        allowed[max(0, r-119):r+120, max(0, c-159):c+160] = False

    for r, c in exclude:
        remove(r, c)
    rng = np.random.default_rng(seed)
    answer = []
    for _ in range(count):
        options = np.flatnonzero(allowed)
        if not len(options):
            break
        position = options[rng.integers(len(options))]
        r, c = map(int, np.unravel_index(position, allowed.shape))
        answer.append([r, c])
        remove(r, c)
    return answer


def prepare(root, work):
    import bench
    import torch
    from surfnet.common import tifxyz
    from surfnet.data.sheet import CELL_UM
    from surfnet.infer.correct import _to_model_grid
    from surfnet.infer.surface import normals

    here = Path(__file__).resolve().parent
    original = json.loads((here.parent / "reading-plan.json").read_text())
    plan = json.loads((here / "windows.json").read_text())
    rng = np.random.default_rng(20261221)
    for winding, data in plan["scans"].items():
        p0, v0, _ = tifxyz.read(root / data["mesh"])
        p, v, _, _ = _to_model_grid(p0, v0, {}, CELL_UM / 9.362)
        normal = normals(torch.as_tensor(p, dtype=torch.float64),
                         torch.as_tensor(v, dtype=torch.bool), None).numpy()
        records = [t for t in plan["cases"] if t["winding"] == winding]
        excluded = [t["origin"] for t in original["cases"] if t["winding"] == winding]
        excluded += [t["origin"] for t in records if t["group"] == "ink"]
        selected = select_origins(v.astype(bool), excluded, plan["seed_base"] + int(winding[1:]))
        if selected != [t["origin"] for t in records if t["group"] == "spatial"]:
            raise ValueError("Check input version and NumPy generator for " + winding)
        surface = {"name": "0139_" + winding, "set": "native", "pitch_um": 9.362}
        case = {"kind": "extend", "layout": "side", "known": 40, "size": 120}
        for t in records:
            name = t["name"]
            bench.build_case(work, surface, 13.0 * 9.4 / 9.362, t["case_index"], case,
                             t["location"], t["origin"], p, v, normal, rng)
            folder = work / "cases" / name
            target = work / "inputs" / name
            bench.user_inputs(folder, surface, target)
            points, known, _ = tifxyz.read(target / "sheet")
            sha = hashlib.sha256(points.astype("<f4").tobytes()).hexdigest()
            if known.sum() != 4800 or sha != t["seed_xyz_sha256"]:
                raise ValueError("Check approved coordinates for " + name)
            print(name, sha)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mesh_root", type=Path, help="directory containing PHerc0139")
    parser.add_argument("work", type=Path, help="new directory for the benchmark and inputs")
    args = parser.parse_args()
    args.work.mkdir(exist_ok=False, parents=True)
    prepare(args.mesh_root, args.work)
