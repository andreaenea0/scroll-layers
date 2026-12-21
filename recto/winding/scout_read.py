"""Read the same 18-plane render in opposite directions and keep both responses."""

import argparse
from pathlib import Path
import numpy as np


def predict(vol, reader):
    if vol.ndim != 3 or vol.shape[2] != 18 or vol.dtype != np.uint8:
        raise ValueError("Expected uint8 H,W,18 from folio_volume")
    h, w, _ = vol.shape
    patch = 256
    stride = 160
    if min(h, w) < patch:
        raise ValueError("Image too small")
    taper = np.hanning(patch).astype("f")
    weight = np.maximum(taper[:, None] * taper[None, :], 1.0e-4)
    output = np.zeros((2, h, w), np.uint8)
    valid = np.zeros((h, w), bool)

    def starts(n):
        return list(range(0, n - patch, stride)) + [n - patch]

    rows = starts(h)
    acc = np.zeros((2, patch, w), np.float32)
    count = np.zeros((patch, w), np.float32)
    for k, i in enumerate(rows):
        usable = np.all(vol[i : i + patch] > 0, axis=2)
        valid[i : i + patch] = usable
        for j in starts(w):
            sl = slice(j, j + patch)
            if not usable[:, sl].any():
                continue
            block = vol[i : i + patch, sl]
            for d, x in enumerate((block[:, :, 1:], block[:, ::-1, 16::-1])):
                a = reader(np.ascontiguousarray(x))
                if d:
                    a = a[:, ::-1]
                acc[d, :, sl] += weight * a
            count[:, sl] += weight
        end = rows[k + 1] if k + 1 < len(rows) else h
        n = end - i
        ok = usable[:n]
        if (count[:n][ok] <= 0).any():
            raise ValueError("Missing predictions")
        scores = acc[:, :n] / np.maximum(count[:n], 1.0e-7)
        if not np.isfinite(scores).all():
            raise ValueError("Bad reader output")
        output[:, i:end] = np.rint(255 * np.clip(scores, 0, 1) * ok).astype(np.uint8)
        acc = np.roll(acc, -n, axis=1)
        acc[:, -n:] = 0
        count = np.roll(count, -n, axis=0)
        count[-n:] = 0
    return dict(forward=output[0], reverse=output[1], valid=valid)


def main():
    from .ink_argus import reader

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("volume", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--weights", type=Path, required=True)
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--fetch-weights", action="store_true")
    args = p.parse_args()
    if args.output.exists():
        p.error("Use a new output file")
    vol = np.load(args.volume, mmap_mode="r", allow_pickle=False)
    read = reader(args.weights, fetch=args.fetch_weights, threads=args.threads)
    data = predict(vol, read)
    with args.output.open("xb") as stream:
        np.savez_compressed(stream, **data)


if __name__ == "__main__":
    main()
