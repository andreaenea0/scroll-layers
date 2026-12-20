"""Run one to three successive VC3D gen_neighbor steps from a single known winding."""

import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

from recto.winding.data import read_xyz, sha
from recto.winding.restore import inputs
from .input import SCANS, scan


def step(seed, direction, data, target, launcher):
    params = dict(
        thread_limit=1,
        mode="gen_neighbor",
        neighbor_dir=direction,
        neighbor_fill=True,
        neighbor_interp_window=5,
        neighbor_max_distance=200,
        neighbor_min_clearance=4,
        neighbor_spike_window=2,
    )
    if target.exists():
        raise FileExistsError(target)
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        cfg = tmp / "params.json"
        cfg.write_text(json.dumps(params), encoding="utf-8")
        folder = tmp / "out"
        folder.mkdir()
        # The older loader mistakes dataset provenance for volume metadata.
        # Expose only the Zarr keys, without changing any source files.
        volume = tmp / "surface.zarr"
        volume.mkdir()
        for key in [".zattrs", ".zgroup", "0", "1", "2", "3", "4", "5"]:
            path = Path(data.local["m7"]).resolve() / key
            (volume / key).symlink_to(path, target_is_directory=path.is_dir())
        cmd = [
            str(launcher.resolve()), "vc_grow_seg_from_seed", "--volume", str(volume),
            "--resume", str(seed.resolve()),
            "--target-dir", str(folder), "--params", str(cfg), "--rng-seed", "0",
        ]
        env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
        subprocess.run(cmd, check=True, env=env)
        result, = folder.glob(f"neighbor_{direction}_*")
        shutil.copytree(result, target)


def run(data, k, direction, steps, out, launcher):
    if not data.local["m7"]:
        raise ValueError("Provide the complete --m7 volume")
    data.validate("m7")
    first = data.grid(k)[0]
    out.mkdir(exist_ok=True, parents=True)
    seed = data.path(k)
    receipt = dict(scroll=data.number, seed=k, direction=direction, source=sha(first), steps=[])
    for j in range(1, steps + 1):
        target = out / f"{k}-{direction}-{j}.tifxyz"
        if target.exists():
            raise FileExistsError(target)
        step(seed, direction, data, target, launcher)
        receipt["steps"].append(sha(read_xyz(target)))
        seed = target
    report = out / f"{k}-{direction}.json"
    report.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    return receipt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scroll", type=int, choices=SCANS)
    parser.add_argument("seed", type=int)
    parser.add_argument("direction", choices=["in", "out"])
    parser.add_argument("steps", type=int, choices=[1, 2, 3])
    parser.add_argument("out", type=Path)
    parser.add_argument("--apprun", required=True, type=Path, help="VC3D AppRun executable")
    inputs(parser)
    args = parser.parse_args()
    receipt = run(scan(args), args.seed, args.direction, args.steps, args.out, args.apprun)
    print(json.dumps(receipt, indent=2))


if __name__ == "__main__":
    main()
