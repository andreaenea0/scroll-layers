# SPDX-License-Identifier: MIT
"""Fixed 17-location normal-ray test on publicly annotated sites."""
import argparse, hashlib, json
from pathlib import Path
import numpy as np
from scipy import ndimage as ndi

from . import ink_window as w, ink_box as box, ink_span_testbed as trial
from .bridge import Bridge


def cells(row):
    pos = row["xyz"][row["known"]][:, ::-1]
    ids, n = np.unique(np.floor(pos / 64).astype(int), axis=0, return_counts=True)
    chosen = []
    for i in np.argsort(-n, kind="stable"):
        if n[i] < 512:
            break
        if all(np.linalg.norm((ids[i] - q) * 64) >= 172 for q in chosen):
            chosen.append(ids[i])
    return np.array(chosen)


def project(row, mask, name, low, grid, valid, prob):
    # Recreate the global float32 coordinates emitted by ink_trace.export.
    ok = np.isfinite(grid).all(-1)
    sheet = np.where(ok[..., None], (grid + low)[..., ::-1], -1).astype("<f4")
    y = row["label"][mask].astype(bool)
    with Bridge(row["xyz"][mask], row["normal"][mask]) as b:
        b.add(sheet, ok, pitch=2.0)
        accepted = b.accepted(unsigned=True)
        track = b.track(mask, trial.PITCH[name], unsigned=True)
        h = b.hits
        rc = 2 * np.stack([h["v"][accepted], h["u"][accepted]])
        score = np.zeros(len(y))
        score[accepted] = ndi.map_coordinates(prob, rc, order=1, mode="constant")
        keep = accepted.copy()
        keep[accepted] = ndi.map_coordinates(valid.astype("f"), rc, order=1, mode="constant") > 0.99999
        out = dict(
            reached=int(accepted.sum()),
            positive=int((accepted & y).sum()),
            readable=int(keep.sum()),
            ink_readable=int((keep & y).sum()),
            largest_mm2=track["largest_mm2"],
            ref_mm2=track["reference_mm2"],
            adjusted=trial.base.ap_reached(y, score, keep),
            vertices=int(ok.sum()),
            grid_xyz_sha256=hashlib.sha256(sheet.tobytes()).hexdigest(),
        )
        return out, accepted.copy()


def evaluate(row, name, j, folder):
    cell = cells(row)[j]
    low = cell * 64 - 192
    starts = np.array(json.loads((folder / "boxes.json").read_bytes()))
    if not np.array_equal(starts, box.corners(cell, low + 448)):
        raise ValueError("Check location or crop")
    pts = row["xyz"][..., ::-1] - low
    mask = row["known"] & ((pts >= 16) & (pts <= 431)).all(-1)
    y = row["label"][mask].astype(bool)
    if not len(y):
        raise ValueError("Empty support")
    decision = w.select(folder)
    choice = dict(selected=decision["order"][0] if decision["order"] else None, **decision["controls"])
    union = np.zeros(len(y), bool)
    results = {}
    for d in dict.fromkeys([*choice.values(), *decision["shortlist"]]):
        if d is None:
            continue
        output, hit = project(row, mask, name, low, *w.lookup(folder, d))
        if d in decision["shortlist"]:
            union |= hit
        results[d] = output
    return dict(
        name=name,
        index=int(j),
        cell=cell.tolist(),
        n=len(y),
        ink=int(y.sum()),
        union_hits=int(union.sum()),
        union_ink=int(y[union].sum()),
        choices=choice,
        shortlist=decision["shortlist"],
        scores=results,
        failures=sum("failure" in u for u in decision["trials"]),
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("name", choices=list(trial.PANEL))
    p.add_argument("out", type=Path)
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--fetch", action="store_true")
    a = p.parse_args()
    data = trial.record(a.cache / "panels", a.name, a.fetch)
    a.out.mkdir(exist_ok=True, parents=True)
    for j, c in enumerate(cells(data)):
        f = a.out / (a.name + "-" + str(j))
        if not (f / "choices" / "selection.json").exists():
            box.run(a.name, c, a.cache, a.fetch, f)
        record = evaluate(data, a.name, j, f)
        print(json.dumps(record, allow_nan=False), flush=True)
        (f / "metrics.json").write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
