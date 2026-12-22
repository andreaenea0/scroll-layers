# SPDX-License-Identifier: MIT
"""Reconstruct the PHerc. 846B point and oriented views in separate passes."""

import argparse
import json
from pathlib import Path
import numpy as np
from .patch_point import square
from .patch_reader import produce
from .sign_fields import sample_patch
from .transfer_846b import VOL


def references(m):
    return dict(center=np.rint(m["center"]).tolist(), axes=m["axes"], size=[448, 448])


def predict(folder, output, vol, read, mode):
    if mode == "points":
        records = json.loads((folder/"points.json").read_bytes())
        if np.asarray(records).shape != (47, 3) or np.asarray(records).dtype.kind != "i":
            raise ValueError("Expected 47 integer ZYX positions")
    elif mode == "oriented":
        records = json.loads((folder/"oriented.json").read_bytes())["marks"]
        if len(records) != 47 or any(set(r) != {"center", "axes", "size"} for r in records):
            raise ValueError("Check oriented marks")
    else:
        raise ValueError(mode)

    def sample(q):
        return sample_patch(vol, q)

    for i, record in enumerate(records):
        dest = output / mode / f"{i:02d}"
        if mode == "points":
            if all((dest/f"00-{k}.npz").is_file() for k in ("curved", "plane")):
                continue
            try:
                view, _ = square(sample, record, vol.shape, 448, -1, True)
            except (ValueError, np.linalg.LinAlgError, FloatingPointError):
                dest.mkdir(parents=True, exist_ok=True)
                for k in ("curved", "plane"):
                    path = dest/f"00-{k}.npz"
                    if not path.exists():
                        with path.open("xb") as f:
                            np.savez(f, score=np.zeros((128,128),"f4"),
                                     zyx=np.full((128,128,3), np.nan,"f4"), failed=True)
                continue
            produce([view], dest, sample, read, ("curved", "plane"))
        else:
            produce([record], dest, sample, read, ("curved", "plane", "minus4", "plus4"))
            produce([references(record)], dest / "square", sample, read, ("curved",))
        print("completed", mode, i+1, flush=True)


def main():
    from .disk_ct import volume
    from .ink_argus import reader

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--mode", choices=("points", "oriented"), required=True)
    p.add_argument("--ct-cache", type=Path, required=True)
    p.add_argument("--weights", type=Path, required=True)
    p.add_argument("--threads", type=int, default=2)
    p.add_argument("--fetch", action="store_true")
    args = p.parse_args()
    vol = volume("PHerc0846B", VOL[:14], args.ct_cache, args.fetch,
                 key=f"PHerc0846B/volumes/{VOL}")
    read = reader(args.weights, fetch=args.fetch, threads=args.threads)
    predict(args.folder, args.output, vol, read, args.mode)


if __name__ == "__main__":
    main()
