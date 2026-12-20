"""Join the native CPU replay to the 439-start run, by exact start ID."""
import argparse
import json
from pathlib import Path

import numpy as np

from . import aggregate, sources


def compare(cache, replay, candidate, plan):
    manifest, published = sources.protocol(cache)
    all_starts = manifest["starts"]
    sample = plan["secondary"]["visual_replay"]
    ids = sample["named_examples_from_baseline"] + sample["ordered_per_scroll_sample"]
    if set(candidate) != set(all_starts):
        raise ValueError("Supply the primary table of 439 scores")
    if set(replay) not in (set(ids), set(all_starts)):
        raise ValueError("Supply the complete planned sample or all 439 rerun results")
    if any(set(row) != {"villa", "refit", "accepted"} for row in replay.values()):
        raise ValueError("Expected Villa, CT refit and CT accept for each start")
    selected = {k: all_starts[k] for k in sorted(replay)}
    report = aggregate.evaluate(selected, replay, name="scroll-layers",
                                candidate={k: candidate[k] for k in selected})
    reference = published["results"]
    report["rerun"] = {}
    for method in sorted(next(iter(replay.values()))):
        differences = [replay[k][method]["coverage"] - reference[k][method]["coverage"]
                       for k in selected]
        report["rerun"][method] = dict(
            identical=sum(replay[k][method] == reference[k][method] for k in selected),
            equal_coverage=differences.count(0.),
            max_abs=float(np.max(np.abs(differences))),
            mean_abs=float(np.mean(np.abs(differences))),
        )
    return report


def render(report):
    n = report["summary"]["villa"]["starts"]
    title = f"# Independent CPU replay on {n} starts"
    text = ("The three alternative columns come from native CT inference using "
            "[the comparison adapter](../comparisons/README.md). "
            "Scroll Layers uses the same IDs from the default run. "
            "The main table in the README uses the published scores.")
    if n == 24:
        text += (" This is the small visual audit sample of three named starts and "
                 "three per scroll chosen by hash. All 24 belong to the 439. "
                 "Treat intervals on this subset as descriptive only.")
    parts = [title, text, aggregate.markdown(report).split("\n\n", 1)[1].strip(),
             "## Rerun versus the original publication",
             "An exact row matches all eleven metrics. Coverage differences below "
             "are absolute percentage points per start before any scroll weighting. "
             "An undefined reverse precision means at least one scroll had no active "
             "starts for that method. CPU interpolation, numerical precision and "
             "ties in nearest-point scoring can affect comparisons."]
    table = ["| Method | Exact rows | Same coverage | Mean gap | Largest gap |",
             "|---|---:|---:|---:|---:|"]
    for method, m in report["rerun"].items():
        table.append(f"| {method} | {m['identical']}/{n} | {m['equal_coverage']}/{n} | "
                     f"{100*m['mean_abs']:.3f} | {100*m['max_abs']:.3f} |")
    parts.append("\n".join(table))
    parts.append("[Attribution and licenses](../DATA_SOURCES.md)")
    return "\n\n".join(parts)+"\n"


def main(argv=None):
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--cache", required=True, type=Path)
    cli.add_argument("--scores", required=True, type=Path,
                     help="report/scores.json from the native CPU replay")
    cli.add_argument("--candidate", default=Path("evidence/candidate.json"), type=Path)
    cli.add_argument("--plan", default=Path("evidence/plan.json"), type=Path)
    args = cli.parse_args(argv)
    tables = [json.loads(p.read_bytes(), object_pairs_hook=aggregate._unique_pairs)
              for p in (args.scores, args.candidate, args.plan)]
    report = compare(args.cache, *tables)
    print(render(report), end="")


if __name__ == "__main__":
    main()
