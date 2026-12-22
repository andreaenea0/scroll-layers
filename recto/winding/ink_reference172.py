# SPDX-License-Identifier: MIT
"""Compare the displayed reference panel with four public TimeSformer maps."""

import argparse
import hashlib
from pathlib import Path
import cv2
import numpy as np
from .ink_line172 import reference


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="Local ink_line172 input folder")
    parser.add_argument("figure", type=Path, help="Pinned external pherc0172_w088.png")
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    data = args.figure.read_bytes()
    if hashlib.sha256(data).hexdigest() != "9559b913502b6787e989170c28e987072e254d2a690acf7195777a1a434eb132":
        raise ValueError("Check the source figure revision")
    ref = cv2.imdecode(np.frombuffer(data, np.uint8), -1)[210:610]
    assert ref.shape == (400, 2160)
    # Use fixed coordinates. No shifts, contrast fitting or clipping.
    rows = np.random.default_rng(20261222).integers(0, 400, size=1024)
    cols = np.random.default_rng(41343).integers(0, 2160, size=1024)
    for scan in (0, 1):
        for j, release in enumerate(("July", "November")):
            full = reference(args.root, scan, j, args.fetch)
            half = cv2.resize(full[:, 480:], (2160, 400), interpolation=cv2.INTER_AREA)
            print(scan, release, np.corrcoef(half[rows, cols], ref[rows, cols])[0, 1])


if __name__ == "__main__":
    main()
