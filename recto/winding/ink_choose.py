# SPDX-License-Identifier: MIT
"""Select a precomputed Ink Window proposal at an approximate position.

No reader checkpoint or CT volume is required once the camera and levels
have been saved. Internally all positions are in ZYX order.
"""
from pathlib import Path
import argparse, json
from types import SimpleNamespace
import numpy as np
from . import ink_window as window, ink_span as span


def save_camera(root, obj, uid):
    record = {k: np.asarray(getattr(obj, k)).tolist() for k in ("base", "center", "ax", "shift")}
    with (Path(root) / "camera.json").open("x") as f:
        json.dump(dict(record, volume_id=uid), f, allow_nan=False)


def scene(root):
    row = json.loads((Path(root) / "camera.json").read_bytes())
    vals = {}
    for k, shape in zip(("base", "center", "ax", "shift"), [(3,), (3,), (3, 3), (2,)]):
        a = np.array(row[k], float)
        if a.shape != shape or not np.isfinite(a).all():
            raise ValueError(f"Check camera {k}")
        vals[k] = a
    if not np.allclose(vals["ax"] @ vals["ax"].T, np.eye(3), atol=1.0e-6):
        raise ValueError("Check orthogonal camera")
    return SimpleNamespace(**vals), row.get("volume_id")


def residual(obj, sheet, marks):
    """Absolute axial distance to a bilinear chart. Require all four vertices."""
    if sheet.shape != (int(obj.shift[0]) + 1, int(obj.shift[1]) + 1, 3):
        raise ValueError("Check grid and camera dimensions")
    loc = (marks - obj.center) @ obj.ax[:2].T
    uv = (loc + obj.shift) * 0.5
    ok = ((uv >= 0) & (uv <= obj.shift)).all(1)
    i, j = np.minimum(np.maximum(0, np.floor(uv)), obj.shift - 1).astype(int).T
    u, v = (uv - np.column_stack((i, j))).T
    a, b, c, d = [sheet[i + di, j + dj].astype(float) for di, dj in [(0, 0), (1, 0), (0, 1), (1, 1)]]
    q = (a * (1 - u[:, None]) + b * u[:, None]) * (1 - v[:, None]) + (
        c * (1 - u[:, None]) + d * u[:, None]
    ) * v[:, None]
    return np.where(ok & np.isfinite(q).all(1), np.abs((marks - q) @ obj.ax[2]), np.inf)


def rank(candidates):
    """Keep the original order at ties. None means no quad within nine voxels."""
    valid = [c for c in candidates if c["distance"] is not None and c["distance"] <= 9]

    def pick(attr, bank):
        return max(bank, key=lambda t: t[attr])["offset"] if bank else None

    return dict(
        selected=pick("guided", valid),
        nearest=pick("neg_distance", valid),
        layout=pick("layout", valid),
        free=pick("rank_score", candidates),
    )


def choose(root, obj, marks, details=False):
    """Return one decision per local click. Earlier decisions do not affect later clicks."""
    marks = np.asarray(marks, dtype=float)
    if marks.ndim != 2 or marks.shape[1] != 3 or not np.isfinite(marks).all():
        raise ValueError("Provide local ZYX triples")
    records = [[] for _ in marks]
    for d in window.OFFSETS:
        with np.load(Path(root) / f"level-{d}.npz", allow_pickle=False) as f:
            rec = json.loads(str(f["record"].item()))
            if rec["offset"] != d:
                raise ValueError("Check the saved proposal order")
            if "failure" in rec:
                continue
            dist = residual(obj, f["sheet"], marks)
        for out, t in zip(records, dist):
            w = float(np.exp(-0.5 * (t / 5.0) ** 2))
            out.append(
                dict(
                    offset=d,
                    distance=float(t) if np.isfinite(t) else None,
                    neg_distance=-float(t) if np.isfinite(t) else None,
                    guided=rec["rank_score"] * w,
                    rank_score=rec["rank_score"],
                    layout=rec["boxes"] ** 4 * w,
                )
            )
    result = []
    for bank in records:
        dec = rank(bank)
        win = next((x for x in bank if x["offset"] == dec["selected"]), None)
        dec["distance"] = win["distance"] if win else None
        if details:
            dec["options"] = bank
        result.append(dec)
    return result


def export(root, dest, obj, uid, match):
    import tifffile

    dest = Path(dest)
    dest.mkdir(exist_ok=False, parents=True)
    (dest / "selection.json").write_text(json.dumps(match, indent=2, allow_nan=False) + "\n")
    if match["selected"] is None:
        return
    sheet, valid, prob = window.lookup(root, match["selected"])
    span.export(dest / "surface.tifxyz", sheet, obj.base, uid)
    tifffile.imwrite(dest / "valid.tif", valid.astype("u1") * 255, metadata=None)
    tifffile.imwrite(dest / "ink.tif", np.where(valid, prob, 0.0), metadata=None)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path, help="Existing Ink Window folder containing camera.json")
    p.add_argument("dest", type=Path, help="New output directory")
    p.add_argument("--xyz", required=True, help="Approximate global location X,Y,Z in native voxels")
    a = p.parse_args()
    obj, uid = scene(a.folder)
    try:
        mark = np.array([float(i) for i in a.xyz.split(",")])[::-1]
    except ValueError:
        p.error("Expected X,Y,Z")
    if mark.shape != (3,) or not np.isfinite(mark).all():
        p.error("Expected a finite X,Y,Z triple")
    match = choose(a.folder, obj, [mark - obj.base], details=True)[0]
    export(a.folder, a.dest, obj, uid, match)
    if match["selected"] is None:
        print("No complete quad within nine voxels. No surface exported.")
        return
    print("Selected offset", match["selected"], "distance in voxels", round(match["distance"], 3))


if __name__ == "__main__":
    main()
