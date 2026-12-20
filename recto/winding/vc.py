"""Run the two one-sided controls with an existing build of VC3D on Linux."""

import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

from .data import PLAN, mesh_path, source_mesh
from .restore import inputs, dataset


def run(k, direction, data, out, launcher):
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
    source_mesh(k, data)
    target = out / f"{k}-{direction}-d"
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
            "--resume", str(mesh_path(k, data.cache).resolve()),
            "--target-dir", str(folder), "--params", str(cfg), "--rng-seed", "0",
        ]
        env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
        subprocess.run(cmd, check=True, env=env)
        result, = folder.glob(f"neighbor_{direction}_*")
        shutil.copytree(result, target)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("split", choices=["study", "development", "test"])
    parser.add_argument("out", type=Path)
    parser.add_argument("--apprun", required=True, type=Path, help="VC3D AppRun executable")
    inputs(parser)
    args = parser.parse_args()
    if not args.m7:
        parser.error("Pass the complete M7 Zarr with --m7")
    data = dataset(args)
    data.validate("m7")
    args.out.mkdir(parents=True, exist_ok=True)
    ids = PLAN["evaluation"][args.split]
    for i in [ids] if args.split == "study" else ids:
        run(i - 1, "out", data, args.out, args.apprun)
        run(i + 1, "in", data, args.out, args.apprun)


if __name__ == "__main__":
    main()
