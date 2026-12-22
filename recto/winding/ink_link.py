# SPDX-License-Identifier: MIT
"""Choose compatible ink-bearing surfaces in overlapping Ink Box searches.

All locations in this module are native ZYX. Graph nodes are the provided
folders in order. Each retained chart keeps its original coordinates and
scores. No surface labels, CT data or additional weights are needed.
"""
import argparse, json, math
from dataclasses import dataclass
from pathlib import Path
import numpy as np
from . import ink_choose as c, ink_window as w


@dataclass
class Box:
    root: Path
    obj: object
    uid: str
    trials: list
    sheets: list
    probes: list

    @property
    def center(self):
        return self.obj.base + 223.5

    @property
    def levels(self):
        return [r["offset"] for r in self.trials]


def load(folder):
    """Load one 448-cube, retaining only the float32 sheets and small samples."""
    root = Path(folder)
    obj, uid = c.scene(root)
    starts = np.array(json.loads((root / "boxes.json").read_bytes()))
    target = np.indices((2, 2, 2)).reshape(3, -1).T * 192 + obj.base
    if (
        starts.shape != target.shape
        or sorted(map(tuple, starts)) != sorted(map(tuple, target))
        or not np.equal(obj.base, np.floor(obj.base)).all()
        or not uid
    ):
        raise ValueError("Check 448-cube origins and volume ID")
    recs = []
    grids = []
    probes = []
    for d in w.OFFSETS:
        with np.load(root / f"level-{d}.npz", allow_pickle=False) as f:
            rec = json.loads(str(f["record"].item()))
            if d != rec["offset"]:
                raise ValueError("Check offset")
            if "failure" in rec:
                continue
            g = f["sheet"]
        if g.shape != (*(obj.shift.astype(int) + 1), 3):
            raise ValueError("Grid does not match camera")
        p = g[::8, ::8].reshape(-1, 3)
        p = p[np.isfinite(p).all(1)].astype(float) + obj.base
        recs.append(rec)
        grids.append(g)
        probes.append(p)
    return Box(root, obj, uid, recs, grids, probes)


def directed(a, b):
    # Evaluate all samples from the first chart in each camera of the second.
    groups = np.repeat(np.arange(len(a.trials)), [len(p) for p in a.probes])
    q = np.concatenate(a.probes) - b.obj.base
    table = np.zeros((len(a.trials), len(b.trials)))
    for j, g in enumerate(b.sheets):
        r = c.residual(b.obj, g, q)
        table[:, j] = np.bincount(groups, np.exp(-0.5 * (r / 4) ** 2), minlength=len(a.trials))
    return table


def edge(a, b):
    sizes = [np.array(list(map(len, box.probes))) for box in (a, b)]
    num = directed(a, b) + directed(b, a).T
    denom = np.add.outer(*sizes)
    return np.divide(num, denom, out=np.zeros_like(num), where=np.multiply.outer(*sizes) > 0)


def eliminate(unary, edges, max_states=6_000_000):
    """Exact max-sum by variable elimination. Return decisions and peak state count.

    Inputs are factors keyed by node index or sorted pair of indices. Keep
    original option order for deterministic tie breaks during elimination.
    Refuse oversized intermediates instead of silently approximating.
    """
    sizes = {i: len(u) for i, u in unary.items()}
    todo = set(sizes)
    factors = [((i,), np.asarray(v, float)) for i, v in sorted(unary.items())]
    for (i, j), v in sorted(edges.items()):
        if i >= j or i not in todo or j not in todo:
            raise ValueError("Invalid edge")
        factors.append(((i, j), np.asarray(v, float)))
    for scope, val in factors:
        if val.shape != tuple(sizes[k] for k in scope) or not val.size or not np.isfinite(val).all():
            raise ValueError("Invalid factor dimensions or scores")
    back = []
    peak = 0
    while todo:
        neighbors = {i: set() for i in todo}
        for scope, _ in factors:
            for i in scope:
                neighbors[i].update(scope)
        picked = min(todo, key=lambda i: (len(neighbors[i]), i))
        scope = tuple(sorted(neighbors[picked]))
        shape = tuple(sizes[k] for k in scope)
        peak = max(peak, math.prod(shape))
        if peak > max_states:
            raise ValueError("Too many overlapping boxes. Split into smaller groups.")
        table = np.zeros(shape, float)
        hold = []
        for sub, v in factors:
            if picked in sub:
                table += v.reshape(tuple(sizes[k] if k in sub else 1 for k in scope))
            else:
                hold.append((sub, v))
        axis = scope.index(picked)
        rest = scope[:axis] + scope[axis + 1 :]
        back.append((picked, rest, table.argmax(axis=axis)))
        if rest:
            hold.append((rest, table.max(axis=axis)))
        factors = hold
        todo.remove(picked)
    solution = {}
    for i, parents, choices in reversed(back):
        solution[i] = int(choices[tuple(solution[p] for p in parents)])
    return solution, peak


def gain(trials, rule):
    values = np.asarray(
        [
            r["rank_score"] if rule == "linked" else r["boxes"] ** 4 if rule == "layout" else 0
            for r in trials
        ],
        float,
    )
    mx = values.max()
    return values / mx if mx > 0 else values


def solve(banks):
    if not banks or len({b.uid for b in banks}) != 1:
        raise ValueError("Need one acquisition")
    if len({tuple(b.center) for b in banks}) != len(banks):
        raise ValueError("Duplicate location")
    active = {i: b for i, b in enumerate(banks) if b.trials}
    edges = {}
    for i, a in active.items():
        for j, b in active.items():
            if j > i and np.linalg.norm(a.center - b.center) <= 300:
                edges[i, j] = edge(a, b)
    out = {
        "acquisition": banks[0].uid,
        "base_zyx": [b.obj.base.astype(int).tolist() for b in banks],
        "edges": [list(k) for k in edges],
        "options": [b.levels for b in banks],
        "rules": {},
    }
    for rule in ("independent", "linked", "agreement", "layout"):
        unary = {
            i: gain(b.trials, "linked" if rule == "independent" else rule) for i, b in active.items()
        }
        cost = {} if rule == "independent" else {pair: 3 * s for pair, s in edges.items()}
        indices, peak = eliminate(unary, cost)
        out["rules"][rule] = dict(
            choices=[banks[i].levels[indices[i]] if i in indices else None for i in range(len(banks))],
            compatibility=[float(t[indices[i], indices[j]]) for (i, j), t in edges.items()],
            peak_states=peak,
            unary=[float(unary[i][indices[i]]) if i in indices else None for i in range(len(banks))],
        )
    return out


def export(dest, banks, record):
    dest = Path(dest)
    dest.mkdir(exist_ok=False, parents=True)
    (dest / "selection.json").write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")
    for j, (b, d) in enumerate(zip(banks, record["rules"]["linked"]["choices"])):
        c.export(b.root, dest / f"box-{j}", b.obj, b.uid, dict(selected=d, box=j))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path, help="New output directory")
    parser.add_argument(
        "boxes", nargs="+", type=Path, help="Overlapping Ink Box output directories from one scan"
    )
    args = parser.parse_args()
    banks = [load(f) for f in args.boxes]
    record = solve(banks)
    export(args.out, banks, record)
    print("Selected offsets", record["rules"]["linked"]["choices"])


if __name__ == "__main__":
    main()
