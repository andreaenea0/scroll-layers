# SPDX-License-Identifier: MIT
"""Fixed PHerc. 846B two-line recognition study. Search and evaluation are separate."""
from pathlib import Path
import numpy as np
from scipy import ndimage as ndi
import json, sys, hashlib, time

from .sign_order import enumeration, count, combined
from .sign_judge import ALPHABET, gray, predictor

COLUMNS = 288 + 64 * np.arange(51)
ROWS = np.array([350, 866])
DY = np.array([-56, 0, 56])
GRAPH = "f9242f5d180197369c161bc1f1f08f73117535d5abeabbadfad184a961c3ea66"
SOURCE = "4573ccb46d22140e67bb8ad8c0c27524c08149dc049da7dcf4b696bf8434ab68"
NAMES = ("center", "minus12", "plus12")


def windows(field):
    """Fixed rectangles. Require complete support in each window."""
    ij = (np.indices((128, 128)) - 63.5) * 352 / 128
    for y0 in ROWS:
        for x in COLUMNS:
            for dy in DY:
                v = ndi.map_coordinates(
                    field,
                    ij + np.array((y0 + dy, x))[:, None, None],
                    order=1,
                    mode="constant",
                    cval=np.nan,
                    output="f4",
                )
                if not np.isfinite(v).all():
                    raise ValueError("Incomplete window")
                yield gray(v)


def scan(src, script, judge, out, *, ordinal=False):
    expected = "75462b5c0016ff9d663225fb4a7338fc841154afb918a01bd2035ae39a509650" if ordinal else GRAPH
    if out.exists():
        raise FileExistsError(out)
    with np.load(src, allow_pickle=False) as f:
        summary = json.loads(str(f["summary"]))
        if (
            f["shifts"].tolist() != [0, -12, 12]
            or hashlib.sha256(f["graph"].tobytes()).hexdigest() != expected
        ):
            raise ValueError("Unexpected graph or shifts")
        if summary["valid"] != summary["sites"]:
            raise ValueError("Full CT support required")
        g = [im for field in f["values"] for im in windows(field)]
    read = predictor(script, judge, 1)
    lp = read(g).reshape(3, 2, 51, 3, 24)
    if not np.isfinite(lp).all():
        raise ValueError("Non-finite log probabilities")
    with out.open("xb") as f:
        np.savez_compressed(f, logp=lp)
    print("O5 windows", len(g), hashlib.sha256(lp.tobytes()).hexdigest())


def report(src, pred):
    if hashlib.sha256(src.read_bytes()).hexdigest() != SOURCE:
        raise ValueError("Check published boxes")
    rows = json.loads(src.read_bytes())
    seq = []
    for line in (2, 3):
        q = sorted(
            [r for r in rows if int(r["line"]) == line and r["certainty"] == "sure"],
            key=lambda r: int(r["position_in_line"]),
        )
        if len(q) != 8 or len({int(r["position_in_line"]) for r in q}) != 8:
            raise ValueError("Check sign order")
        seq.append([ALPHABET.index(r["letter"]) for r in q])
    with np.load(pred) as f:
        lp = f["logp"]
    if lp.shape != (3, 2, 51, 3, 24):
        raise ValueError("Unexpected emissions")
    output = {}
    for name, p in zip((*NAMES, "constant"), [*lp, np.full_like(lp[0], -np.log(24.0))]):
        a, b = [enumeration(logp, s, COLUMNS, DY) for logp, s in zip(p, seq)]
        if (len(a), len(b)) != (1680, 10080):
            raise ValueError("Order count changed")
        output[name] = dict(line2=count(a), line3=count(b), joint=combined(a, b))
    print(json.dumps(output, allow_nan=False))


if __name__ == "__main__":
    if sys.argv[1] in ("scan", "scan-ordinal"):
        scan(*map(Path, sys.argv[2:]), ordinal=sys.argv[1] == "scan-ordinal")
    elif sys.argv[1] == "score":
        report(*map(Path, sys.argv[2:]))
    else:
        raise SystemExit("scan chart.npz script.py weights folder.npz | score boxes.json folder.npz")
