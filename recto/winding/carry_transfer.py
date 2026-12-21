"""Transfer a fixed one-slice guide into the remainder of PHerc. 1203 bands."""

import argparse
import json
from pathlib import Path
import cv2
import numpy as np
from scipy.spatial import cKDTree

from . import carry, carry_controls, folio, folio_transfer as old


def hits(q, p, ok):
    """Minimum XY point-to-segment distance clipped at nine, with exact hits to eight."""
    result = np.full(len(q), 9.0)
    active = ok[1:] & ok[:-1]
    if not active.any() or not len(q):
        return result
    a = p[:-1][active].astype(float)
    e = p[1:][active] - a
    length2 = (e * e).sum(-1)
    radius = np.sqrt(length2) * 0.5 + 8.00001
    ids = cKDTree(q).query_ball_point(a + 0.5 * e, radius)
    count = [len(j) for j in ids]
    if not sum(count):
        return result
    j = np.concatenate([x for x in ids if len(x)]).astype(int)
    i = np.repeat(np.arange(len(a)), count)
    dx = q[j] - a[i]
    t = np.clip((dx * e[i]).sum(-1) / np.maximum(length2[i], 1.0e-12), 0, 1)
    d = np.linalg.norm(dx - t[:, None] * e[i], axis=1)
    np.minimum.at(result, j, d)
    return result


def compare(w, g, valid, guide, name, raw, final):
    q = folio.global_grid(w, final)
    ok = carry.usable(w, raw) & carry.usable(w, final)
    d = np.full(valid.shape, np.nan)
    for k in range(len(g)):
        d[k, valid[k]] = hits(g[k, valid[k], :2], q[k, :, :2], ok[k])
    dist = abs(w.zs - w.zs[guide])[:, None]
    info = folio.inspect(q)

    def report(start):
        h = d[valid & (dist >= start)]
        return [len(h), *[int((h <= n).sum()) for n in (2, 4, 8)]]

    checked = carry.check_rows(q, substeps=1)
    return dict(
        method=name,
        far=report(280),
        all=report(40),
        end=report(388),
        outside=int((~ok).sum()),
        vertices=int(ok.size),
        slices_with_contacts=len(checked["contact_slices"]),
        contacts=checked["contact_pairs"],
        opposing_triangles=info["opposing_triangles"],
        opposing_neighbors=info["opposing_neighbors"],
        longest_edge=info["maximum_edge"],
    )


def test(scan, items, lo):
    zs = np.arange(lo, lo + old.EDGE + 1, 4)
    for i, (tag, g, v, _) in enumerate(items):
        for row in [0, len(zs) - 1]:
            if not v[row, ::16].all():
                raise ValueError("Check guide sites")
            xy = g[row, ::16, :2]
            w = folio.Window(scan, xy[None], zs, old.BOX)
            if i == 0 and row == 0:
                field = folio.field(w)
                velocity = carry.motion(w, field)
                flow = carry_controls.optical(w)
            base, pins, gap = carry.seed(w, xy, row)
            results = []
            for name, q, final, side in carry_controls.methods(
                w, base, pins, row, field, velocity, flow
            ):
                r = compare(w, g, v, row, name, q, final)
                r["side"] = int(side)
                results.append(r)
            yield dict(id=tag, start_z=lo, guide_z=int(zs[row]), methods=results)


def main():
    from .ink_region import source

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("scan", type=Path)
    p.add_argument("meshes", type=Path, help="Local copy of PHerc1203/segments/raw")
    args = p.parse_args()
    cv2.setNumThreads(1)
    meshes = {i: old.load(args.meshes / ("auto_grown_" + i)) for i in old.IDS}
    data = source(args.scan)
    for lo in old.Z0:
        for report in test(data, list(old.inputs(meshes, lo)), lo):
            print(json.dumps(report, allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
