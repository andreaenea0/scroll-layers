"""Audit the recorded trial, or compare a fresh run before opening any answers."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from .overlap_trial import ROOT, digest
from .paired_trial import GROW, METHODS, SITES, hole, load_blind, read, version

PLAN = "a5a8783f71979681c8a53603b9ab1ae928aad37f883539e3d53978237b7448a1"
NOTE = "92a8c1af7c0a253e71b1a6e199c543a7f6c6737256b495ea51c1a21aad38868d"
REPORT = "ed4b1cae5b4bb1183f6c4b676c3bb3b41f4e46304f251df9b06ef0610beeebcd"


def document(part, expected):
    data = (ROOT/"evidence"/part).read_bytes()
    if sha256(data).hexdigest() != expected:
        raise ValueError(f"Different evidence file {part}")
    return json.loads(data)


def checksums(rows):
    s = json.dumps(rows, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return sha256(s.encode()).hexdigest()


# The paired runs preceded the explicit VC3D Z > 0 rule. Keep the two
# versions distinct and permit only this exact, documented reader update.
OLD_READER = "28d220b55987be6c4b02e84ecba0378fddaafea6116b411b3d9ece3dc4475ac9"
READER = "c32f557e877803825d350831f19bf0246445de97ac882b2792146b826b52aa3d"


def check_inputs(cache):
    """Compare every original plane to the old nonnegative-XYZ convention."""
    import tifffile
    from .paired_inputs import inputs, manifest

    meshes, _ = inputs(cache)
    vertices = 0
    zmin = np.inf
    for key, spec in manifest()["meshes"].items():
        folder = cache/spec["path"]
        raw = np.stack([tifffile.imread(folder/(m+".tif")) for m in "xyz"], axis=-1).astype(np.float32)
        ok = np.isfinite(raw).all(-1) & (raw >= 0.).all(-1)
        if not np.array_equal(np.where(ok[..., None], raw, -1.), meshes[key]):
            raise ValueError(f"TIFXYZ reader changes coordinates in {key}")
        vertices += int(ok.sum())
        zmin = min(zmin, float(raw[ok, 2].min()))
    if len(meshes) != 35 or vertices != 1792914 or zmin != 746.208740234375:
        raise ValueError("Check number of meshes, vertices and minimum Z")
    print("Both reader conventions agree on", vertices, "vertices in", len(meshes), "meshes, minimum Z", zmin)


def published():
    plan = document("paired-plan.json", PLAN)
    note = document("paired-runtime.json", NOTE)
    report = document("revised/paired-native.json", REPORT)
    script = "bench/paired_trial.py"
    reader = "scroll_layers/tifxyz.py"
    actual = version()
    recorded = plan["sources"]
    expected = {**recorded, script: note["shipped_source"], reader: READER}
    prior = (ROOT/script).read_bytes().replace(b"timeout=710", b"timeout=180")
    if (actual != expected or recorded != report["sources"] or recorded[reader] != OLD_READER or
            recorded[script] != sha256(prior).hexdigest() or
            recorded[script] != note["first_source"] or note["initial_plan"] != PLAN or
            plan["sites"] != SITES or report["sites"] != SITES or
            report["inpaint"] != GROW or plan["release"]["grow"] != GROW):
        raise ValueError("Selection, native tool or numerical sources changed")
    rows = {k: [r["results"][m] for m in METHODS] for k, r in report["records"].items()}
    if len(rows) != 141 or checksums(rows) != note["all_sites"]:
        raise ValueError("Published output checksums do not match the pre-score record")
    return rows, report


def replay(out, expected):
    sites, blank = load_blind(out)
    if sites.keys() != expected.keys():
        raise ValueError("Check case selection")
    src = version()
    rows = {}
    changed = []
    for key, site in sorted(sites.items()):
        sl, missing = hole(site)
        p = blank[site["source"]][sl]
        info, grids = read(out/"predictions"/(key+".npz"), key, src, ~missing, p)
        rows[key] = [digest(grids[m]) for m in METHODS]
        for m, old, new in zip(METHODS, expected[key], rows[key]):
            if old != new:
                changed.append((key, m, old, new))
        mode = "donor" if info["donor"]["status"] == "refined" else "ct"
        if not np.array_equal(grids["combined"], grids[mode]):
            raise ValueError(f"Check combined candidate at {key}")
    print(len(rows)*len(METHODS), "prediction arrays checked,", len(changed), "differences")
    print(checksums(rows))
    if changed:
        for record in changed:
            print(*record)
        raise ValueError("Numerical reproduction differs, compare errors separately")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, help="directory with new blind inputs and predictions")
    parser.add_argument("--cache", type=Path, help="compare both TIFXYZ validity rules on the pinned input meshes")
    args = parser.parse_args()
    expected, _ = published()
    print(len(expected), "published cases", checksums(expected))
    if args.cache:
        check_inputs(args.cache)
    if args.out:
        replay(args.out, expected)


if __name__ == "__main__":
    main()
