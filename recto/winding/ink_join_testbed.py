# SPDX-License-Identifier: MIT
"""Common-support evaluation of one merged grid against the individual inputs."""
import argparse, json, time
from pathlib import Path
import numpy as np
from . import ink_join as join, ink_link as link, ink_window as w
from . import ink_span_testbed as trial, ink_box_testbed as box
from .bridge import Bridge

ARMS = {
    "linked": ("linked", "robust"),
    "simple": ("linked", "control"),
    "independent": ("independent", "robust"),
}
FAILURES = (
    "No complete output quad",
    "No complete input cells",
    "No visible, unambiguous chart with a complete output cell",
    "No complete supported output quad",
    "Unsupported face in merged mesh",
)


def build(banks, record, out):
    info = {}
    for arm, (rule, mode) in ARMS.items():
        dest = out / arm
        t = time.monotonic()
        try:
            arrays, report = join.run(banks, record, dest, rule=rule, mode=mode)
        except (ValueError, ArithmeticError) as exc:
            if str(exc) not in FAILURES:
                raise
            info[arm] = {"failure": str(exc)}
        else:
            info[arm] = dict(
                seconds=time.monotonic() - t,
                order=report["order"],
                inputs=report["input_indices"],
                discarded=report.get("discarded_quads"),
                used=[s["used_vertices"] for s in report["sources"]],
            )
            del arrays
    return info


def evaluate(name, row, banks, record, folder, info):
    loc = box.cells(row)
    if len(loc) != len(banks):
        raise ValueError("Check inventory")
    mask = np.zeros_like(row["known"], bool)
    for b, cell in zip(banks, loc):
        low = cell * 64 - 192
        if not np.array_equal(b.obj.base, low) or b.uid != trial.PANEL[name][0][:14]:
            raise ValueError("Check box order and volume")
        pos = row["xyz"][..., ::-1] - low
        mask |= (pos >= 16).all(-1) & (pos <= 431).all(-1)
    known = row["known"]
    mask &= known

    def score(arrays, base):
        if arrays is None:
            return dict(
                reached=0,
                positive=0,
                readable=0,
                ink_readable=0,
                largest_mm2=0,
                adjusted=0,
                vertices=0,
                second=0,
            )
        r, _ = box.project(row, mask, name, base, *arrays)
        grid = arrays[0]
        ok = np.isfinite(grid).all(-1)
        g = np.where(ok[..., None], (grid + base)[..., ::-1], -1).astype("<f4")
        with Bridge(row["xyz"][mask], row["normal"][mask]) as rays:
            rays.add(g, ok, pitch=2.0)
            r["second"] = int(rays.masks()["ambiguous"].sum())
        return r

    arms = {}
    for label in ARMS:
        fn = folder / label
        arms[label] = score(None if "failure" in info[label] else join.read(fn), np.zeros(3))

    def single(j, rule):
        d = record["rules"][rule]["choices"][j]
        return score(w.lookup(banks[j].root, d) if d is not None else None, banks[j].obj.base)

    arms["first"] = single(0, "independent")
    inputs = [single(i, "linked") for i in range(len(banks))]
    best = {k: max(r[k] for r in inputs) for k in ["reached", "positive", "largest_mm2", "adjusted"]}
    return dict(
        name=name,
        n=int(mask.sum()),
        ink=int(row["label"][mask].sum()),
        panel=int(known.sum()),
        panel_ink=int(row["label"][known].sum()),
        arms=arms,
        inputs=inputs,
        best=best,
        diagnostics=info,
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("name", choices=list(trial.PANEL))
    p.add_argument("boxes", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--cache", type=Path, required=True)
    a = p.parse_args()
    n = {"PHerc0009B": 3, "PHerc0841": 6, "PHerc0500P2": 8}[a.name]
    banks = [link.load(a.boxes / f"{a.name}-{i}") for i in range(n)]
    record = link.solve(banks)
    a.out.mkdir(exist_ok=False, parents=True)
    info = build(banks, record, a.out)
    row = trial.record(a.cache / "panels", a.name, False)
    metrics = evaluate(a.name, row, banks, record, a.out, info)
    (a.out / "metrics.json").write_text(json.dumps(metrics, indent=2, allow_nan=False) + "\n")
    for k, v in metrics["arms"].items():
        print(k, v["positive"], v["largest_mm2"], v["adjusted"])


if __name__ == "__main__":
    main()
