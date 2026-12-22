# SPDX-License-Identifier: MIT
"""Compare sign orders with two endpoint positions on a flattened line.

The placement function needs neither labels nor individual sign boxes.
The evaluation below uses the published PHerc. 846B annotations.
"""
import argparse
from pathlib import Path
import numpy as np
from itertools import permutations
import hashlib, json
from scipy.special import logsumexp
from scipy import ndimage as ndi

from . import ribbon_graph as graph, ribbon_flat as flat, ribbon_order as original
from .sign_order import count, combined
from .sign_judge import ALPHABET, gray, predictor, wins
from .transfer_846b import Page

HASHES = {
    "ct": original.GRAPH,
    "ordinal": "75462b5c0016ff9d663225fb4a7338fc841154afb918a01bd2035ae39a509650",
    "lower": "d3a8f77d19fda6169f5b32355a8fe0e7b5fffaaba907648ecaad58777c84449b",
}
CONFIG = {"ct": (2, 3), "ordinal": (2, 3), "lower": (6, 7)}
SLOTS = {2: [1, 2, 3, 4, 5, 6, 7, 9], 3: list(range(2, 10)), 6: list(range(8)), 7: list(range(7))}
SIGMA = 90.0


def lattice(chart):
    if chart != "lower":
        return original.ROWS, original.COLUMNS
    return np.array([280, 880]), 256 + 64 * np.arange(44)


def centers(rows, columns, dy=original.DY):
    y, x, d = np.meshgrid(rows, columns, dy, indexing="ij")
    return np.stack((y + d, x), -1)


def emissions(logp, yx, ends, slots, sigma=SIGMA):
    """Marginal class log probabilities per slot. Coordinates in row, column order."""
    a = np.asarray(logp, dtype=float)
    yx = np.asarray(yx, dtype=float)
    q = np.asarray(ends, dtype=float)
    s = np.asarray(slots, dtype=float)
    if a.ndim < 2 or a.shape[-1] != 24 or yx.shape != (*a.shape[:-1], 2) or q.shape != (2, 2):
        raise ValueError("Check positions and 24-class predictions")
    if s.ndim != 1 or len(s) < 2 or np.any(np.diff(s) <= 0) or not np.isfinite(sigma) or sigma <= 0:
        raise ValueError("Check slot indices and uncertainty")
    if not all(np.isfinite(v).all() for v in (a, yx, q, s)):
        raise ValueError("Non-finite inputs")
    t = (s - s[0]) / (s[-1] - s[0])
    ideal = q[0] + t[:, None] * (q[1] - q[0])
    penalty = -0.5 * np.sum((yx.reshape(1, -1, 2) - ideal[:, None]) ** 2, axis=-1) / sigma**2
    penalty -= logsumexp(penalty, axis=1, keepdims=True)
    return logsumexp(a.reshape(1, -1, 24) + penalty[:, :, None], axis=1)


def permutation_margins(logp, labels):
    seq = tuple(int(i) for i in labels)
    if len(seq) > 8 or len(seq) < 1 or len(logp) != len(seq):
        raise ValueError("Use one to eight slots")
    choices = np.array(sorted(set(permutations(seq))), dtype=int)
    scores = logp[np.arange(len(seq)), choices].sum(1)
    return scores - logp[np.arange(len(seq)), seq].sum()


def unrestricted(logp, labels):
    """Count all equally weighted strings scoring at least as well as a given one."""

    def sums(rows):
        v = np.zeros(1)
        for row in rows:
            v = (v[:, None] + row).ravel()
        return v

    n = len(labels)
    if not 1 <= n <= 8 or logp.shape != (n, 24):
        raise ValueError("Use one to eight 24-class slots")
    diff = logp - logp[np.arange(n), labels][:, None]
    return combined(sums(diff[: n // 2]), sums(diff[n // 2 :]))


def report_per_view(values, labels):
    result = {}
    for key, sl in [("all", slice(None)), ("interior", slice(1, -1))]:
        margins = []
        lines = []
        for a, b in zip(values, labels):
            q, y = a[sl], b[sl]
            v = permutation_margins(q, y)
            margins.append(v)
            w, n = wins(q, y[None])
            lines.append(
                dict(
                    order=count(v),
                    different_pairs=n,
                    correct_pairs=float(w[0]),
                    top1=int(
                        (q[np.arange(len(y)), y] > np.partition(q, -2, axis=1)[:, -2] + 1.0e-9).sum()
                    ),
                    positions=len(y),
                    alphabet=unrestricted(q, y),
                )
            )
        result[key] = dict(lines=lines, joint=combined(*margins))
    return result


def digest(a):
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


def validate(f, chart):
    if digest(f["graph"]) != HASHES[chart] or f["shifts"].tolist() != [0, -12, 12]:
        raise ValueError("Check graph or depth controls")
    ss = json.loads(str(f["summary"]))
    if ss["valid"] != ss["sites"]:
        raise ValueError("Full CT support required")


def lower_scan(src, script, judge, out):
    chart = "lower"
    if out.exists():
        raise FileExistsError(out)
    yx = centers(*lattice(chart))
    ij = (np.indices((128, 128)) - 63.5) * 352 / 128
    views = []
    with np.load(src, allow_pickle=False) as f:
        validate(f, chart)
        data = f["values"]
        for img in data:
            for c in yx.reshape(-1, 2):
                v = ndi.map_coordinates(
                    img, ij + c[:, None, None], order=1, mode="constant", cval=np.nan, output="f4"
                )
                if not np.isfinite(v).all():
                    raise ValueError("Incomplete fixed window")
                views.append(gray(v))
    read = predictor(script, judge, 1)
    lp = read(views).reshape(3, *yx.shape[:-1], 24)
    if not np.isfinite(lp).all():
        raise ValueError("Non-finite scores")
    with out.open("xb") as f:
        np.savez_compressed(
            f, logp=lp, graph=HASHES[chart], points=yx, field_digest=digest(data), logp_digest=digest(lp)
        )
    print("O5 windows", len(views), digest(lp))


def evaluate(source, work, score, windows, chart):
    page = Page(source)
    cfg = json.loads((work / "mid5.json").read_text())
    yx = centers(*lattice(chart))
    with np.load(score, allow_pickle=False) as f, np.load(windows, allow_pickle=False) as d:
        validate(f, chart)
        g = flat.Map(graph.Frame(cfg, 4), f["graph"])
        lp = d["logp"]
        if lp.shape != (3, *yx.shape[:-1], 24):
            raise ValueError("Check window dimensions")
        if chart == "lower" and (
            str(d["graph"]) != HASHES[chart]
            or str(d["logp_digest"]) != digest(lp)
            or not np.array_equal(d["points"], yx)
            or str(d["field_digest"]) != digest(f["values"])
        ):
            raise ValueError("Check prediction provenance")
    labels = []
    endpoints = []
    slots = []
    for line in CONFIG[chart]:
        rows = sorted(
            [r for r in page.rows if int(r["line"]) == line], key=lambda r: int(r["position_in_line"])
        )
        positions = np.array([int(r["position_in_line"]) for r in rows])
        if not np.array_equal(np.diff(positions), np.diff(SLOTS[line])):
            raise ValueError("Check occupied slots")
        uv = np.array([np.reshape(r["box_yx"], (2, 2)).mean(0) - 0.5 for r in (rows[0], rows[-1])])
        p, _, ok = page.points(uv)
        if not ok.all():
            raise ValueError("Missing endpoint")
        endpoints.append(g.project(p))
        slots.append(SLOTS[line])
        labels.append(np.array([ALPHABET.index(r["letter"]) for r in rows]))
    result = {}
    for key, data in zip((*original.NAMES, "constant"), [*lp, np.full_like(lp[0], -np.log(24.0))]):
        values = [emissions(*v) for v in zip(data, yx, endpoints, slots)]
        result[key] = report_per_view(values, labels)
    return dict(chart=chart, lines=CONFIG[chart], sigma=SIGMA, logp_sha256=digest(lp), views=result)


def check():
    from itertools import product

    rng = np.random.default_rng(42)
    a = rng.normal(size=(3, 24))
    y = np.array([0, 2, 0])
    n = 0
    for v in product(range(24), repeat=3):
        n += int(a[np.arange(3), v].sum() >= a[np.arange(3), y].sum() - 1.0e-9)
    assert unrestricted(a, y)["rank"] == n
    assert len(permutation_margins(a, y)) == 3
    uniform = emissions(
        np.full((4, 3, 24), -np.log(24.0)),
        centers([3], np.arange(4))[0],
        np.array([[3, 0], [3, 3]]),
        [1, 2, 4],
    )
    assert np.allclose(uniform, -np.log(24.0))
    assert count(permutation_margins(uniform, y))["rank"] == 3
    assert unrestricted(uniform, y)["rank"] == 24**3
    assert unrestricted(np.zeros((8, 24)), np.arange(8))["rank"] == 24**8
    print("Placement, ties and alphabet counts passed")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest="mode", required=True)
    modes.add_parser("check")
    s = modes.add_parser("scan-lower")
    for p in ("score", "script", "judge", "output"):
        s.add_argument(p, type=Path)
    e = modes.add_parser("evaluate")
    e.add_argument("chart", choices=CONFIG)
    for p in ("page", "work", "score", "windows"):
        e.add_argument(p, type=Path)
    a = parser.parse_args()
    if a.mode == "check":
        check()
    elif a.mode == "scan-lower":
        lower_scan(a.score, a.script, a.judge, a.output)
    else:
        print(json.dumps(evaluate(a.page, a.work, a.score, a.windows, a.chart), allow_nan=False))


if __name__ == "__main__":
    main()
