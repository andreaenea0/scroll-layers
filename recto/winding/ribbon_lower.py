# SPDX-License-Identifier: MIT
"""Use the published CT fit unchanged, with the larger Y extent of the lower crop."""
from pathlib import Path
import json, sys, hashlib
import numpy as np
from . import ribbon_scan as ct


def fit(work, cache):
    ct.BOX["lower"] = ((3584, 2560, 2048), (5120, 4608, 5120))
    cache.mkdir(parents=True, exist_ok=True)
    ct.init(cache, "lower")
    cfg = json.loads((work / "mid5.json").read_text())
    vol, o, s = ct.load(cache, "lower")
    out = ct.flow.fit(vol, o, s, cfg)
    for k, h in out.items():
        with (work / (k + ".npy")).open("xb") as fd:
            np.save(fd, h)
        print(k, h.shape, hashlib.sha256(h.tobytes()).hexdigest())


if __name__ == "__main__":
    fit(Path(sys.argv[1]), Path(sys.argv[2]))
