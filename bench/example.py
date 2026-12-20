"""Fetch one public seven-point prompt and trace it on the CPU.

Run from the checkout after installing the package. Default is one of
the three published CanadaApollo6 example IDs. No mesh download is needed.
"""

import argparse
import json
from pathlib import Path
import tempfile

from . import sources
from scroll_layers.cli import main as trace_cli


EXAMPLE = "PHerc1447-x03375-y04625-z11478"


def main(argv=None):
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--id", default=EXAMPLE, help="published seven-point start ID")
    cli.add_argument("--cache", required=True, type=Path)
    cli.add_argument("--out", required=True, type=Path)
    cli.add_argument("--fetch", action="store_true", help="permit public downloads")
    cli.add_argument("--workers", default=4, type=int)
    cli.add_argument("--save-prompt", type=Path, help="also save the detached prompt to a new file")
    args = cli.parse_args(argv)
    doc, _ = sources.protocol(args.cache, fetch=args.fetch)
    if args.id not in doc["starts"]:
        cli.error("Unknown start ID")
    sites = {args.id: doc["starts"][args.id]}
    record = sources.prompts(sites)[args.id]
    content = json.dumps(record, indent=2, allow_nan=False)+"\n"
    if args.save_prompt:
        with args.save_prompt.open("x", encoding="utf-8") as f:
            f.write(content)
    with tempfile.TemporaryDirectory() as folder:
        prompt = Path(folder)/"prompt.json"
        prompt.write_text(content, encoding="utf-8")
        options = ["trace", "--prompt", str(prompt), "--cache", str(args.cache),
                   "--out", str(args.out), "--workers", str(args.workers)]
        if args.fetch:
            options.append("--fetch")
        return trace_cli(options)


if __name__ == "__main__":
    raise SystemExit(main())
