# SPDX-License-Identifier: MIT
"""Project an exported patch onto all known public sites inside its CT box."""
from pathlib import Path
import argparse, hashlib, json
import numpy as np
from scipy import ndimage as ndi

from . import ink_span_testbed as trial
from .bridge import Bridge


def assess_public(name, a):
    import tifffile

    spec = json.loads((a.out / ("focus.json" if a.project else "patch.json")).read_bytes())
    low = np.array(spec["origin_zyx"])
    high = low + np.array(spec["size_zyx"])
    sheet = np.stack([tifffile.imread(a.out / "patch.tifxyz" / (v + ".tif")) for v in "xyz"], -1)
    valid = np.isfinite(sheet).all(-1) & (sheet >= 0).all(-1)
    stack = tifffile.imread(a.out / "stack.tif")
    assert stack.shape[0] == 18
    assert (stack[9] == tifffile.imread(a.out / "surface.tif")).all()
    if a.v4:
        prob = tifffile.imread(a.out / "ink.tif")
        assert prob.shape == stack.shape[1:] and np.isfinite(prob).all()
    available = tifffile.imread(a.out / "valid.tif") > 0
    assert available.shape == stack.shape[1:]
    if a.project:
        for k, digest in spec["blocks_sha256"].items():
            assert hashlib.sha256((a.out / "ct.zarr" / "0" / k).read_bytes()).hexdigest() == digest
    if not spec["source"].endswith("/" + name + "/volumes/" + trial.PANEL[name][0]):
        raise ValueError("Check acquisition")
    row = trial.record(a.cache / "panels", name, a.fetch)
    order = row["known"].copy()
    Z = row["xyz"][..., ::-1]
    order &= ((Z >= low + 16) & (Z <= high - 17)).all(axis=-1)
    y = row["label"][order].astype(bool)
    with Bridge(row["xyz"][order], row["normal"][order]) as b:
        b.add(sheet, valid, pitch=2.0)
        accepted = b.accepted(unsigned=True)
        track = b.track(order, trial.PITCH[name], unsigned=True)
        score = dict(
            n=len(y),
            reached=int(accepted.sum()),
            positive=int((accepted & y).sum()),
            ink=int(y.sum()),
            area_mm2=track["reference_mm2"],
            largest=track["largest_mm2"],
            vertices=int(valid.sum()),
            sheet_digest=hashlib.sha256(sheet.tobytes()).hexdigest(),
            stack_shape=list(stack.shape),
            supported=int(available.sum()),
        )
        if a.v4:
            h = b.hits
            sc = np.zeros(len(y))
            rc = np.stack([h["v"][accepted], h["u"][accepted]]) * 2
            q0 = ndi.map_coordinates(prob, rc, order=1, mode="constant")
            ok = ndi.map_coordinates(available.astype("f"), rc, order=1, mode="constant") > 0.99999
            sc[accepted] = q0
            keep = accepted.copy()
            keep[accepted] = ok
            score["readable"] = int(keep.sum())
            score["ap"] = trial.base.ap_reached(y, sc, keep)
    return score


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("panel", choices=list(trial.PANEL))
    p.add_argument("out", type=Path)
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--fetch", action="store_true")
    a = p.parse_args()
    a.project = (a.out / "focus.json").is_file()
    a.v4 = (a.out / "ink.tif").is_file()
    print(json.dumps(assess_public(a.panel, a), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
