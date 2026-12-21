"""What fraction of Trace coverage can be reached by one edge-connected surface?"""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import find_objects, label

from .polar import quads
from .solver import faces, incident
from .sweep_test import Scan, assess, grid, ordered, targets


def split(root, policy):
    for name, _ in ordered(root, True):
        q = grid(name, root)
        quality = np.load(root / name / "quality.npy", allow_pickle=False)
        if not np.isin(quality, [0, 1, 2]).all():
            raise ValueError("Check quality codes")
        if policy == "observed":
            q[quality != 1] = -1
            if faces(q).any():
                yield name, q
            continue
        if policy != "split":
            raise ValueError("Check policy")
        t, n = label(faces(q))
        for j, (r, c) in enumerate(find_objects(t), 1):
            area = t[r, c] == j
            keep = incident(area)
            if not np.array_equal(quads(keep), area):
                raise ValueError(f"Induced cells in {name}")
            x = q[r.start : r.stop + 1, c.start : c.stop + 1].copy()
            x[~keep] = -1
            yield f"{name}-{j}", x


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("trace", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--fetch", type=Path, required=True)
    p.add_argument("--atlas", type=Path, required=True)
    args = p.parse_args()
    args.out.mkdir(parents=True)
    t = targets(Scan(139, args.fetch, online=True), args.atlas)
    for policy in ("split", "observed"):
        result = assess(t, split(args.trace, policy), registered=37)
        (args.out / (policy + ".json")).write_text(json.dumps(result, allow_nan=False) + "\n")
        print(json.dumps([policy, len(result["components"]), result["summary"]]))


if __name__ == "__main__":
    main()
