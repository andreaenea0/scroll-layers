"""Trace separated parts of a possible intermediate sheet of PHerc. 139."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import label

from recto.stack.input import Scan, measure

from .data import PLAN, save
from .evaluate import baselines
from .restore import inputs
from .solver import area_map, describe, fit, incident, inside, prominence, prune, smooth


def propose(f):
    """Select complete patches from the flanks and M7 only. Never read a target here."""
    a = f["active"]
    if not a.any():
        return {}, dict(
            rays=0, peaks=0, components=0, area=0.0, maximum=0.0, extra=0, extra_area=0.0
        )
    visible = prominence(f) > 50
    rate = smooth(visible.astype(float), a, 6.0)
    q = prune(fit(f)[0], f["Q"])
    base = prune(np.where((a & (rate >= 0.5))[..., None], q, -1), f["Q"])
    area = area_map(base)
    tags, n = label(area > 0)
    sizes = np.bincount(tags.ravel(), weights=area.ravel(), minlength=n + 1)
    sizes[0] = 0
    zone = sizes[tags] >= 0.25
    keep = incident(zone)
    selected = np.where(keep[..., None], base, -1)
    extra = (area_map(selected) > 0) & ~zone
    report = dict(
        rays=int(a.sum()),
        peaks=int(visible[a].sum()),
        components=int((sizes >= 0.25).sum()),
        area=round(float(area_map(selected).sum()), 5),
        maximum=round(float(sizes.max()), 5),
        extra=int(extra.sum()),
        extra_area=round(float(area[extra].sum()), 5),
    )
    if extra.any():
        raise ValueError("Selected vertices connect across a rejected component")
    return dict(full=q, regional=selected), report


def alternatives(f, proposed):
    """Ablation. Apply the same region to local peaks and midpoint; recheck triangles."""
    keep = inside(proposed["regional"])
    out = baselines(f)
    for k in list(out):
        out["regional_" + k] = prune(np.where(keep[..., None], out[k], -1), f["Q"])
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    keys = sorted(map(int, PLAN["meshes"]))
    for key in ("inner", "outer"):
        parser.add_argument(key, type=int, choices=keys, metavar=key.upper())
    parser.add_argument("out", type=Path, help="New directory for independent review")
    parser.add_argument(
        "--local", action="store_true", help="Also trace local peaks on the selected region"
    )
    inputs(parser)
    args = parser.parse_args()
    if args.out.exists() or args.inner >= args.outer:
        parser.error("Use increasing indices and a new output directory")
    v = Scan(139, args.fetch or args.offline, online=args.fetch is not None, m7=args.m7)
    f, scale, identity = measure(v, args.inner, args.outer, 1)
    q, report = propose(f)
    args.out.mkdir(parents=True)
    data = dict(input=identity, selection=report, outputs={})
    if report["components"]:
        outputs = {"regional": q["regional"]}
        if args.local:
            outputs["regional_local"] = alternatives(f, q)["regional_local"]
        for k, x in outputs.items():
            info = describe(x, f["Q"])
            if not info["quads"]:
                continue
            info["xyz_sha256"] = save(args.out / (k + ".tifxyz"), x, scale)
            data["outputs"][k] = info
    s = json.dumps(data, indent=2, allow_nan=False)
    (args.out / "report.json").write_text(s + "\n", encoding="utf-8")
    print(s)


if __name__ == "__main__":
    main()
