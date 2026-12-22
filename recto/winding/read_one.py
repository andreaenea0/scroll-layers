# SPDX-License-Identifier: MIT
"""Apply a direction-aware reader to one CT stack on a fitted sheet."""
import argparse
from itertools import product
from pathlib import Path
import sys
import numpy as np
import tifffile


def load_reader(version, cache, fetch=False, threads=1):
    """Provide one model(block, valid) callable. Takes H,W,17 CT intensities."""
    if version == "v4":
        from .ink_reread import v4

        return v4(cache / "reader-v4.pth", fetch, threads)
    if version == "v3":
        from .ink_reader_v3 import reader

        path = cache / "reader-v3.pth"
    elif version == "argus":
        from .ink_argus import reader

        path = cache / "argus-v3.pth"
    else:
        raise ValueError("Check reader")
    apply = reader(path, fetch=fetch, threads=threads)

    def model(block, valid):
        h, w = valid.shape
        # The public cube versions see multiples of 32. Pad only on the far
        # edges, with missing intensities, and crop before any weighting.
        values = np.pad(block, ((0, -h % 32), (0, -w % 32), (0, 0)))
        out = apply(values)
        if out.shape != values.shape[:2]:
            raise ValueError("Check reader stride")
        return out[:h, :w]

    return model


def direction(model, block, valid):
    """Ink Cube face_scores with the validity mask passed to Reader V4 too."""
    keep = valid & (block > 0).all(axis=2)
    a = model(np.ascontiguousarray(block[::-1, ::-1, 1:]), valid[::-1, ::-1])[::-1, ::-1]
    b = model(np.ascontiguousarray(block[::-1, :, 16::-1]), valid[::-1, :])[::-1, :]
    if a.shape != valid.shape or b.shape != valid.shape:
        raise ValueError("Check reader size")
    if keep.sum() < 10:
        return 0.5 * (a + b)
    diff = float(a[keep].std()) - float(b[keep].std())
    w = float(1 / (1 + np.exp(np.clip(-100 * diff, -60, 60))))
    return w * a + (1 - w) * b


def read(block, valid, model, *, face=True):
    """Score CT only, before seeing any reference correspondence."""
    if (
        block.shape != (*valid.shape, 18)
        or block.dtype != np.uint8
        or valid.ndim != 2
        or valid.dtype != bool
    ):
        raise ValueError("Expected uint8 H,W,18 stack and matching boolean mask")
    if np.any(block[~valid]):
        raise ValueError("Expected zero CT outside valid support")
    if not valid.any():
        raise ValueError("Empty support")
    if not face:
        from . import ink_span

        prob = ink_span.read(block, valid, model)
    else:
        prob = np.zeros(valid.shape, "f4")
        h, w = valid.shape
        for i, j in product(range(0, h, 256), range(0, w, 256)):
            if not valid[i : i + 256, j : j + 256].any():
                continue
            y, x = max(0, i - 64), max(0, j - 64)
            part = np.s_[y : i + 320, x : j + 320]
            z = direction(model, block[part], valid[part])
            prob[i : i + 256, j : j + 256] = z[i - y : i - y + 256, j - x : j - x + 256]
    if not np.all((prob >= 0) & (prob <= 1)):
        raise ValueError("Expected finite probabilities")
    return prob


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("patch", type=Path, help="Directory from ink_phase_focus")
    p.add_argument("output", type=Path, help="New float32 TIFF")
    p.add_argument("--reader", choices=["v3", "argus", "v4"], default="v3")
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--plain", action="store_true")
    a = p.parse_args()
    if a.threads < 1 or a.output.exists():
        p.error("Use positive threads and a new output file")
    block = np.moveaxis(tifffile.imread(a.patch / "stack.tif"), 0, -1).copy()
    valid = tifffile.imread(a.patch / "valid.tif") > 0
    from . import ink_setup

    src = a.cache / "villa-reader"
    if not a.fetch and not all((src / k).is_file() for k in ink_setup.FILES):
        p.error("Missing sources. Use --fetch to populate cache.")
    ink_setup.install(src)
    sys.path.insert(0, str(src.resolve()))
    value = read(block, valid, load_reader(a.reader, a.cache, a.fetch, a.threads), face=not a.plain)
    value[~valid] = 0
    with a.output.open("xb") as f:
        tifffile.imwrite(f, value, metadata=None, photometric="minisblack")


if __name__ == "__main__":
    main()
