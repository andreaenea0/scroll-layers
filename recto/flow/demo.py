"""Reproduce the winding 35 correction using the saved input points and public tiles."""

import argparse
import hashlib
import json
from pathlib import Path
import uuid

import numpy as np
import tifffile

import fit
from volume import Volumes


FIXTURE = "078d7c7adcf9a69b3cdfa3e4bc5f78583409cbfbe691890069d6d4b897b1fd11"
BEFORE = "a4cc3f992ae5ddc345073760cd45564b1943f21764e214d91a8595c97e8c7030"
AFTER = "8be1bdfafcbda2a4dc29ea0298015899ae66b339e80e0048b6384f8bc29c6158"
RESULT = "bb41728c1d86af76b90464422387aad965c20f83322558d0f927fc6aa044a7d4"


def save_input(folder, points, digest):
    if hashlib.sha256(points.tobytes()).hexdigest() != digest:
        raise ValueError("Unexpected input coordinates")
    folder.mkdir()
    data = points[(points > 0).all(-1)]
    header = dict(
        uuid=str(uuid.uuid4()), type="seg", format="tifxyz", volume="20250728140407",
        scale=[0.19726085124315212, 0.19726085124315212], tiff_dimensions=[224, 224],
        bbox=[data.min(0).tolist(), data.max(0).tolist()],
    )
    for k, image in zip("xyz", np.moveaxis(points, -1, 0)):
        tifffile.imwrite(folder / (k + ".tif"), image, photometric="minisblack",
                         byteorder="<", metadata=None)
    (folder / "meta.json").write_text(json.dumps(header, indent=2) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="new directory for inputs and result")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--fetch", type=Path, metavar="CACHE", help="download missing public tiles")
    mode.add_argument("--offline", type=Path, metavar="CACHE", help="use cached tiles only")
    args = parser.parse_args()
    fixture = Path(__file__).with_name("w035.npz")
    if hashlib.sha256(fixture.read_bytes()).hexdigest() != FIXTURE:
        parser.error("Use w035.npz from the same revision as this program")
    out = args.output
    if out.exists():
        parser.error("Choose a new directory for the example")
    out.mkdir(parents=True)
    before, after = out / "approved.tifxyz", out / "proposal.tifxyz"
    points = np.full((224, 224, 3), -1, dtype="<f4")
    with np.load(fixture, allow_pickle=False) as data:
        points[52:172, 12:52] = data["approved"]
        save_input(before, points, BEFORE)
        points[52:172, 52:172] = data["proposal"]
        save_input(after, points, AFTER)
    first, second = fit.read(before), fit.read(after)
    grid = Volumes(args.fetch or args.offline, args.fetch is not None, None, None)
    updated, report = fit.refine(first, second, "right", grid.sample)
    report["tiles"] = {kind: len(keys) for kind, keys in grid.used.items()}
    report["matches_example_xyz"] = report["sha256"] == RESULT
    fit.write(out / "flow", updated, after, second[2], report)
    print(json.dumps(report, indent=2))
    if not report["matches_example_xyz"]:
        print("XYZ differs from the original run. Check versions and input data before comparing.")
    print("Inspect flow/review.tifxyz with the proposal. Parts of this fit exceed the profile radius.")


if __name__ == "__main__":
    main()
