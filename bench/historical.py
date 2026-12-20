"""Prepare the first seven-point numerical study in a separate directory."""
import argparse
from hashlib import sha256
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
HEADER = "c509774b616e563a0e07e4b30caa95776b42aca42f8a807b31ac51f6a61e8432"
SUPPORT = ("bench/__init__.py", "bench/limited.py", "bench/panels.py", "bench/panel_data.py",
           "scroll_layers/__init__.py", "scroll_layers/enclosure.cpp", "setup.py",
           "pyproject.toml", "LICENSE")


def prepare(out):
    doc = (ROOT/"evidence/experiment.json").read_bytes()
    if sha256(doc).hexdigest() != HEADER:
        raise ValueError("Initial experiment manifest mismatch")
    sources = json.loads(doc)["files"]
    early = json.loads((ROOT/"bench/study-v1.json").read_bytes())
    if set(early) != {"scroll_layers/"+k for k in ("trace.py", "volume.py", "_geometry.py")}:
        raise ValueError("Unexpected historical versions")
    files = {f: (ROOT/f).read_bytes() for f in SUPPORT}
    for name, digest in sources.items():
        data = early[name].encode() if name in early else (ROOT/name).read_bytes()
        if sha256(data).hexdigest() != digest:
            raise ValueError("Numerical source differs from initial study at "+name)
        files[name] = data
    out.mkdir(parents=True)
    for name, data in files.items():
        target = out/name
        target.parent.mkdir(exist_ok=True, parents=True)
        with target.open("xb") as file:
            file.write(data)
    print("Verified", len(sources), "numerical sources for the first study")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True, help="directory that does not exist")
    prepare(parser.parse_args().out)
