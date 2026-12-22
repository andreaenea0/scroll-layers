# SPDX-License-Identifier: MIT
"""Open a single continuous TIFXYZ across nearby Ink Box searches."""
import argparse, json
from pathlib import Path
import numpy as np
import tifffile

from . import ink_link as link, ink_merge as merger, ink_window as w


def charts(banks, choices):
    if len(choices) != len(banks):
        raise ValueError("Check number of requested boxes")
    return [(b, *w.lookup(b.root, d)) for b, d in zip(banks, choices) if d is not None]


def write(folder, r, volume):
    folder = Path(folder)
    folder.mkdir(exist_ok=False, parents=True)
    r.export(folder / "surface.tifxyz", volume)
    tifffile.imwrite(folder / "valid.tif", r.valid.astype("u1") * 255, metadata=None)
    tifffile.imwrite(folder / "ink.tif", r.prob.astype("f"), metadata=None)
    tifffile.imwrite(folder / "owner.tif", r.owner.astype("i2"), metadata=None)
    (folder / "diagnostics.json").write_text(json.dumps(r.diagnostics, indent=2, allow_nan=False) + "\n")
    g, v, p = read(folder)
    same = (
        np.array_equal(g, r.grid, equal_nan=True)
        and np.array_equal(v, r.valid)
        and np.array_equal(p, r.prob)
    )
    if not same or not np.array_equal(tifffile.imread(folder / "owner.tif"), r.owner):
        raise IOError("Merged grid or raster readback failed")
    return g, v, p


def read(folder):
    folder = Path(folder)
    g = np.stack([tifffile.imread(folder / "surface.tifxyz" / (k + ".tif")) for k in "zyx"], -1)
    g[(g < 0).any(-1)] = np.nan
    return g, tifffile.imread(folder / "valid.tif") > 0, tifffile.imread(folder / "ink.tif")


def run(banks, record, folder, *, rule="linked", mode="robust"):
    choice = record["rules"][rule]["choices"]
    inputs = charts(banks, choice)
    if not inputs:
        raise ValueError("No complete output quad")
    result = merger.merge(inputs, mode=mode)
    result.diagnostics.update(
        selected_offsets=choice,
        input_indices=[j for j, d in enumerate(choice) if d is not None],
        rule=rule,
    )
    out = write(folder, result, record["acquisition"])
    (Path(folder) / "selection.json").write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")
    return out, result.diagnostics


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("boxes", nargs="+", type=Path, help="Existing Ink Box folders, one acquisition")
    parser.add_argument("--rule", choices=["linked", "independent"], default="linked")
    parser.add_argument("--mode", choices=["robust", "control"], default="robust")
    a = parser.parse_args()
    if not 1 <= len(a.boxes) <= 8 or a.out.exists():
        parser.error("Use a new folder and one to eight input boxes")
    banks = [link.load(f) for f in a.boxes]
    record = link.solve(banks)
    arrays, diag = run(banks, record, a.out, rule=a.rule, mode=a.mode)
    print("Selected offsets", diag["selected_offsets"], "Used inputs", diag["order"])
    print("Vertices", int(np.isfinite(arrays[0]).all(-1).sum()), "Valid pixels", int(arrays[1].sum()))


if __name__ == "__main__":
    main()
