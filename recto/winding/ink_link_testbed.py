# SPDX-License-Identifier: MIT
"""Fixed evaluation on the ranked Ink Box folders."""
import argparse, json
from pathlib import Path
import numpy as np
from . import ink_link as link, ink_window as w, ink_box_testbed as box
from . import ink_span_testbed as trial


def evaluate(name, row, banks, record):
    chosen = box.cells(row)
    if len(chosen) != len(banks):
        raise ValueError("Check number of boxes")
    results = []
    for j, (cell, b) in enumerate(zip(chosen, banks)):
        low = cell * 64 - 192
        if not np.array_equal(low, b.obj.base) or trial.PANEL[name][0][:14] != b.uid:
            raise ValueError("Check acquisition, box order and origins")
        pts = row["xyz"][..., ::-1] - low
        mask = row["known"] & ((pts >= 16) & (pts <= 431)).all(-1)
        if not mask.any():
            raise ValueError("Empty support")
        choices = {key: value["choices"][j] for key, value in record["rules"].items()}
        scores = {}
        for d in dict.fromkeys(choices.values()):
            if d is not None:
                scores[d] = box.project(row, mask, name, low, *w.lookup(b.root, d))[0]
        results.append(
            dict(
                name=name,
                index=j,
                cell=cell.tolist(),
                n=int(mask.sum()),
                ink=int(row["label"][mask].astype(bool).sum()),
                choices=choices,
                scores=scores,
            )
        )
    return dict(name=name, decision=record, boxes=results)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("name", choices=list(trial.PANEL))
    p.add_argument("boxes", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--cache", type=Path, required=True)
    a = p.parse_args()
    roots = [
        a.boxes / f"{a.name}-{j}"
        for j in range({"PHerc0009B": 3, "PHerc0841": 6, "PHerc0500P2": 8}[a.name])
    ]
    banks = [link.load(root) for root in roots]
    record = link.solve(banks)
    link.export(a.out, banks, record)
    row = trial.record(a.cache / "panels", a.name, False)
    result = evaluate(a.name, row, banks, record)
    (a.out / "metrics.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    for rule, v in record["rules"].items():
        print(rule, v["choices"])


if __name__ == "__main__":
    main()
