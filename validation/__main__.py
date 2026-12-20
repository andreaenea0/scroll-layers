"""Reproduce the two secondary scroll studies from a source checkout."""

import argparse
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    steps = parser.add_subparsers(dest="step", required=True)
    for name, description in (
        ("prepare", "Generate and verify the frozen prompts"),
        ("predict", "Trace every prompt using only CT and starter points"),
        ("score", "Check saved predictions against the withheld references"),
        ("registration", "Check alignment of the source coordinates"),
        ("panel", "Draw the Paris comparison for authorized local inspection only"),
    ):
        step = steps.add_parser(name, help=description)
        step.add_argument("study", choices=("paris",) if name == "panel" else ("paris", "native"))
        step.add_argument("--work", type=Path, required=True, help="Local work directory outside the source tree")
        if name != "score":
            step.add_argument("--fetch", action="store_true", help="Allow requests for public data")
        if name == "score":
            step.add_argument("--verify", action="store_true", help="Compare every number to the supplied scores")
    args = parser.parse_args()
    root = args.work / args.study
    if args.step == "prepare":
        from .sources import prepare
        prepare(args.study, root, args.fetch)
    elif args.step == "predict":
        from .predict import predict
        predict(args.study, root, args.fetch)
    elif args.step == "registration":
        from .registration import check
        check(args.study, root, args.fetch)
    else:
        from .score import evaluate
        evaluate(args.study, root, verify=getattr(args, "verify", False),
                 panel=args.step == "panel", fetch=getattr(args, "fetch", False))


if __name__ == "__main__":
    main()
