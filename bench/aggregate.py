r"""Reproduce the 439-start tables and compare a new method with all nine arms.

Run from the repository root with Python 3.10+ and NumPy. Keep input JSON
outside the repository. Omit --candidate and --name for a reference replay.

    python -m bench.aggregate --starts /data/starts.json --scores /data/scores1.json \
        --candidate /data/new.json --name ours --json /tmp/report.json \
        --markdown /tmp/report.md

new.json must map every start ID to the eleven values from bench.metric.score.
Include stopped starts. Never substitute zero scores for missing experiments.
The CLI checks the published tables first and writes aggregate results only.
For Python use evaluate(manifest["starts"], published["results"], candidate=rows).

Independent implementation of CanadaApollo6's evaluation protocol for PR 3024.
Reference files, parameter choices, and original performance targets:
https://huggingface.co/CanadaApollo6/sheet-tracer-ct-accept/tree/36262f70820155b196e5c2cd3468923011e34201/eval
"""

import argparse
import hashlib
import json
import math
import re
from pathlib import Path

import numpy as np


_SEED = 151215
_DRAWS = 10_000
_TOLERANCE = 2e-12
_FIELDS = ("coverage", "within", "early", "late", "missed", "steps", "quads")
_COUNTS = ("starts", "usable", "full_steps", "folded", "cells",
           "predicted", "matched", "distant")
_ARMS = ("villa", "villa40", "villa30", "villa20", "villa10",
         "unfiltered", "refit", "risk10", "accepted")
_URL = ("https://huggingface.co/CanadaApollo6/sheet-tracer-ct-accept/tree/"
        "36262f70820155b196e5c2cd3468923011e34201/eval")


def _validate(row, where):
    for key in (*_FIELDS, "bad", "predicted", "reverse", "off"):
        value = row.get(key)
        if key in _FIELDS[:5]:
            good = type(value) in (float, int) and 0 <= value <= 1
        else:
            good = type(value) is int and value >= 0
        if not good:
            raise ValueError(f"{where} has a missing or invalid {key}")
    if (row["bad"] > row["quads"] or row["steps"] > 12
            or not row["reverse"] + row["off"] <= row["predicted"] <= row["quads"]
            or row["coverage"] > row["within"] + _TOLERANCE
            or row["within"] + row["missed"] > 1 + _TOLERANCE):
        raise ValueError(f"{where} has inconsistent counts or rates")


def _average(values):
    return None if not values or None in values else math.fsum(values) / len(values)


def _pooled(s):
    for name, count in (("pooled_reverse", "matched"), ("pooled_off", "distant")):
        s[name] = s[count] / s["predicted"] if s["predicted"] else None
    return s


def _summary(rows):
    active = [r for r in rows if r["predicted"]]
    means = {k: _average([r[k] for r in rows]) for k in _FIELDS}
    for k in ("off", "reverse"):
        means[k] = _average([r[k] / r["predicted"] for r in active])
    means.update(starts=len(rows), usable=len(active),
                 full_steps=sum(r["steps"] == 12 for r in rows))
    for key, field in (("folded", "bad"), ("cells", "quads"), ("predicted", "predicted"),
                       ("matched", "reverse"), ("distant", "off")):
        means[key] = sum(r[field] for r in rows)
    return _pooled(means)


def _shared(columns, baseline, method):
    """Reverse precision over only starts where both methods returned faces."""
    pairs = [(a, b) for a, b in zip(columns[baseline], columns[method], strict=True)
             if min(a["predicted"], b["predicted"]) > 0]
    out = {"n": len(pairs)}
    for i, key in enumerate((baseline, "candidate")):
        out[key] = _average([p[i]["reverse"] / p[i]["predicted"] for p in pairs])
    return out


def _combine(rows, totals):
    return {k: (sum(r[k] for r in rows) if k in totals
                else _average([r[k] for r in rows])) for k in rows[0]}


def _resampled_means(data, draws, spatial):
    """Resample strata separately but preserve pairing across methods.

    The multinomial weights for a block apply to every start in it. Thus the
    denominator of a spatial draw depends on the sizes of the sampled blocks.
    Draw each matrix in one call to reproduce the released random sequence.
    """
    rng = np.random.default_rng(_SEED)
    total = np.zeros((draws, data[0][0].shape[1]))
    for values, block in data:
        group = block if spatial else np.arange(len(values))
        count = int(group.max()) + 1
        sample = rng.integers(count, size=(draws, count))
        sample += (np.arange(draws) * count)[:, None]
        multiplicity = np.bincount(sample.ravel(), minlength=draws * count)
        weights = multiplicity.reshape(draws, count)[:, group]
        weighted = np.einsum("ij,jk->ik", weights, values)
        total += weighted / weights.sum(axis=1, keepdims=True)
    return total / len(data)


def _intervals(values, replicates, i, j):
    delta = values[:, i] - values[:, j]
    record = {"change": float(delta.mean()), "minimum": float(delta.min())}
    for key, means in replicates.items():
        record[key] = np.quantile(means[:, i] - means[:, j], [.025, .975]).tolist()
    return record


def _targets(summary, gains, vs_refit):
    """Original accepted-arm targets only. These are not prize criteria."""
    delta = gains["accepted"]
    prec = [summary[m]["reverse"] for m in ("accepted", "villa", "refit")]
    rate = summary["accepted"]["pooled_off"]
    return {
        "villa_gain": delta["change"] >= .10,
        "refit_gain": vs_refit["change"] >= .05,
        "by_scroll": min(delta["minimum"], vs_refit["minimum"]) >= -.05,
        "intervals": min(delta["patch"][0], vs_refit["patch"][0]) > 0,
        "precision": None not in prec and prec[0] >= max(prec[1:]) - .01,
        "distant": rate is not None and rate < .005,
    }


def evaluate(starts, results, *, candidate=None, name="ours", draws=_DRAWS):
    """Aggregate start-keyed maps. The baseline must be named villa.

    results[id][method] and candidate[id] are plain bench.metric.score outputs.
    gains reports each method minus villa. comparisons reports the selected
    method minus each other method, with 95% paired coverage intervals.
    """
    if not starts or set(starts) != set(results):
        raise ValueError("Reference scores must exactly cover the start manifest")
    if type(draws) is not int or draws <= 0:
        raise ValueError("draws must be a positive integer")
    methods = sorted(next(iter(results.values())))
    if "villa" not in methods or any(sorted(r) != methods for r in results.values()):
        raise ValueError("All starts must contain the same methods including villa")
    if candidate is not None:
        if set(candidate) != set(starts):
            raise ValueError("Candidate scores must exactly cover the start manifest")
        if name in methods or not re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_.-]*", name):
            raise ValueError("Use a distinct method name containing letters, digits, ._-")
        methods.append(name)
    focus = name if candidate is not None else "accepted"
    ids_by_scroll = {}
    for key in sorted(starts):
        ids_by_scroll.setdefault(starts[key]["scroll"], []).append(key)

    columns, scrolls, shared, data = {}, {}, {}, []
    for scroll, ids in sorted(ids_by_scroll.items()):
        col = columns[scroll] = {}
        for m in methods:
            if candidate is not None and name == m:
                col[m] = [candidate[k] for k in ids]
            else:
                col[m] = [results[k][m] for k in ids]
            for key, row in zip(ids, col[m], strict=True):
                _validate(row, f"{key}/{m}")
        scrolls[scroll] = {m: _summary(col[m]) for m in methods}
        shared[scroll] = {m: _shared(col, "villa", m) for m in methods}
        xyz = np.asarray([starts[k]["seed"][3] for k in ids], dtype=float)
        if xyz.shape != (len(ids), 3) or not np.isfinite(xyz).all():
            raise ValueError("Each seed must provide a finite XYZ centre")
        blocks = np.unique(np.floor(xyz / 1024), axis=0, return_inverse=True)[1]
        table = np.array([[r["coverage"] for r in col[m]] for m in methods], float)
        data.append((table.T, blocks.ravel()))

    summary = {}
    for m in methods:
        summary[m] = _pooled(_combine([v[m] for v in scrolls.values()], _COUNTS))
        summary[m]["shared"] = _combine([v[m] for v in shared.values()], {"n"})
    observed = np.stack([x.mean(axis=0) for x, _ in data])
    draws_by_unit = {k: _resampled_means(data, draws, k == "block")
                     for k in ("patch", "block")}

    def contrast(m, baseline, common=False):
        diff = _intervals(observed, draws_by_unit, methods.index(m), methods.index(baseline))
        if common:
            pair = [_shared(col, baseline, m) for col in columns.values()]
            diff["common"] = _combine(pair, {"n"})
        return diff

    gains = {m: contrast(m, "villa") for m in methods}
    report = {
        "summary": summary, "gains": gains, "scrolls": scrolls, "shared": shared,
        "blocks": [int(b.max()) + 1 for _, b in data], "draws": draws,
    }
    if "accepted" in methods and "refit" in methods:
        report["vs_refit"] = contrast("accepted", "refit", True)
        report["checks"] = _targets(summary, gains, report["vs_refit"])
    if focus in methods:
        report["focus"] = focus
        report["comparisons"] = {m: contrast(focus, m, True) for m in methods if m != focus}
    return report


def verify(starts_doc, scores_doc):
    """Rebuild and compare every published aggregate, failing on any discrepancy.

    The CT download log and the individual geometry scores are inputs, not
    conclusions of this check. No CT or mesh files are opened here.
    """
    starts = starts_doc["starts"]
    if (len(starts) != 439 or scores_doc["draws"] != _DRAWS
            or {s["scroll"] for s in starts.values()} != set(starts_doc["test_scrolls"])
            or len(starts_doc["test_scrolls"]) != 7):
        raise ValueError("Expected the complete 439-start, seven-scroll benchmark")
    report = evaluate(starts, scores_doc["results"])
    if set(report["summary"]) != set(_ARMS):
        raise ValueError("Expected the nine published methods")
    errors = []

    def compare(result, published, path):
        if type(result) is not type(published):
            raise ValueError(f"Different aggregate types at {path}")
        if isinstance(result, dict):
            if result.keys() != published.keys():
                raise ValueError(f"Different entries at {path}")
            for k, item in result.items():
                compare(item, published[k], f"{path}.{k}")
        elif isinstance(result, list):
            if len(result) != len(published):
                raise ValueError(f"Different array lengths at {path}")
            for i, item in enumerate(result):
                compare(item, published[i], f"{path}[{i}]")
        else:
            diff = abs(result - published) if isinstance(result, float) else int(result != published)
            if not diff < _TOLERANCE:
                raise ValueError(f"Published value differs at {path}")
            errors.append(diff)

    for k in ("scrolls", "shared", "summary", "gains", "vs_refit", "checks", "blocks", "draws"):
        compare(report[k], scores_doc[k], k)
    report["verification"] = {
        "entries": len(errors), "maximum_error": max(errors), "tolerance": _TOLERANCE,
        "source": _URL, "seed": _SEED,
    }
    return report


def markdown(report):
    """Format concise comparison tables. All fractions are percentages in print."""
    focus = report["focus"]
    methods = [focus] + [m for m in _ARMS if m in report["summary"] and m != focus]
    methods.extend(m for m in report["summary"] if m not in methods)

    def pct(x, decimals=2):
        return "—" if x is None else f"{100 * x:.{decimals}f}%"

    def bounds(interval):
        return f"[{100 * interval[0]:+.2f}, {100 * interval[1]:+.2f}]"

    lines = [
        f"# Seven-point sheet extension · {focus}",
        "",
        f"Each of the {len(report['scrolls'])} scrolls has equal weight. "
        "Coverage includes every start, even when tracing stops. Reverse precision "
        "averages the matched fractions on starts with predicted faces. The distant "
        "rate pools all predicted faces across scrolls.",
        "",
        "| Method | Coverage | Reverse precision | Usable starts | Distant faces | Distant rate | Folded faces |",
        "|---|---:|---:|---:|---:|---:|---:|",
    ]
    for method in methods:
        s = report["summary"][method]
        lines.append(
            f"| {method} | {pct(s['coverage'])} | {pct(s['reverse'])} | "
            f"{s['usable']}/{s['starts']} | {s['distant']}/{s['predicted']} | "
            f"{pct(s['pooled_off'], 3)} | {s['folded']} |"
        )
    lines.extend([
        "",
        f"## Coverage difference in percentage points · {focus} minus each alternative",
        "",
        f"Paired 95% intervals use {report['draws']:,} bootstrap draws within scrolls "
        f"and seed {_SEED}. Spatial draws resample {sum(report['blocks'])} occupied "
        "1,024-voxel cubes, keeping starts in each cube together. "
        "Precision columns use only starts where both methods returned faces. "
        "A dash indicates an undefined rate.",
        "",
        "| Alternative | Difference | By start | By block | Lowest scroll difference | Shared starts | "
        f"{focus} precision | Alternative precision |",
        "|---|---:|---:|---:|---:|---:|---:|---:|",
    ])
    for method in methods[1:]:
        r = report["comparisons"][method]
        joint = r["common"]
        lines.append(
            f"| {method} | {100*r['change']:+.2f} | {bounds(r['patch'])} | "
            f"{bounds(r['block'])} | {100*r['minimum']:+.2f} | {joint['n']} | "
            f"{pct(joint['candidate'])} | {pct(joint[method])} |"
        )
    scrolls = list(report["scrolls"])
    lines.extend([
        "", "## Coverage by scroll", "",
        "| Method | " + " | ".join(scrolls) + " |",
        "|---|" + "---:|" * len(scrolls),
    ])
    for method in methods:
        row = [pct(report["scrolls"][s][method]["coverage"]) for s in scrolls]
        lines.append(f"| {method} | " + " | ".join(row) + " |")
    if "verification" in report:
        audit = report["verification"]
        lines.extend([
            "", "## Reference replay", "",
            f"The aggregate check matched {audit['entries']:,} entries in the supplied "
            f"reference tables within {audit['tolerance']:g}. This reuses the supplied "
            "per-start scores. It does not rerun inference or establish physical sheet identity.",
            "",
            f"[CanadaApollo6 evaluation records]({_URL}) · "
            "[Villa PR 3024](https://github.com/ScrollPrize/villa/pull/3024)",
        ])
    return "\n".join(lines) + "\n"


def _unique_pairs(items):
    doc = dict(items)
    if len(doc) != len(items):
        raise ValueError("Duplicate JSON key")
    return doc


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--starts", type=Path, required=True, help="published starts.json")
    parser.add_argument("--scores", type=Path, required=True, help="published scores1.json")
    parser.add_argument("--candidate", type=Path, help="new start ID to score mapping")
    parser.add_argument("--name", default="ours", help="name for the new method")
    parser.add_argument("--json", type=Path, help="write the complete aggregate report")
    parser.add_argument("--markdown", type=Path, help="write the tables instead of printing them")
    args = parser.parse_args(argv)
    paths = [p.resolve() for p in (args.starts, args.scores, args.candidate,
                                    args.json, args.markdown) if p]
    if len(paths) != len(set(paths)):
        parser.error("Use separate paths for the inputs and both outputs")
    hashes = {}

    def read(path, key):
        data = path.read_bytes()
        hashes[key] = hashlib.sha256(data).hexdigest()
        return json.loads(data, object_pairs_hook=_unique_pairs)

    try:
        manifest = read(args.starts, "starts")
        scores = read(args.scores, "scores")
        report = verify(manifest, scores)
        if args.candidate:
            checked = report["verification"]
            report = evaluate(manifest["starts"], scores["results"],
                              candidate=read(args.candidate, "candidate"), name=args.name)
            report["verification"] = checked
        report["sha256"] = hashes
        tables = markdown(report)
        if args.json:
            args.json.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n",
                                 encoding="utf-8")
        if args.markdown:
            args.markdown.write_text(tables, encoding="utf-8")
        else:
            print(tables, end="")
    except (OSError, KeyError, IndexError, AttributeError, TypeError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
