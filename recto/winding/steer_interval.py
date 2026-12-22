# SPDX-License-Identifier: MIT
"""Paired crop resampling for the second-mark experiment."""
import json
from pathlib import Path
import sys
import numpy as np


def bootstrap(rows, seed=20261222, draws=10000):
    names = sorted({r["name"] for r in rows})
    methods = ["guide", "random", "one"]
    rng = np.random.default_rng(seed)
    scores = np.zeros((draws, 3, 2))
    for name in names:
        subset = [r for r in rows if r["name"] == name]
        table = np.array([[r["n"]] + [r[m][j] for m in methods for j in (1, 2)] for r in subset])
        take = rng.integers(len(table), size=(draws, len(table)))
        sums = table[take].sum(axis=1)
        scores += (sums[:, 1:]/sums[:, :1]).reshape(draws, 3, 2)/len(names)
    return {m:np.percentile(100*(scores[:, 0]-scores[:, j]), [2.5, 97.5], axis=0).tolist()
            for j,m in enumerate(methods[1:], 1)}


if __name__ == "__main__":
    print(json.dumps(bootstrap(json.loads(Path(sys.argv[1]).read_bytes())["crops"])))
