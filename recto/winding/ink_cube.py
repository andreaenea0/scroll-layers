"""Generate dense 3D ink scores from one 256³ uint8 crop, on CPU."""

import argparse
import json
import time
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from .ink_field import Leaves


def face_scores(reader, block, valid):
    """Choose one reader direction softly, from the sheet response itself.

    Rotate both reader frames a half turn in the page. Put each response
    back on the same pixel centers before comparing their spatial spread.
    No dependence on subsequent query points or adjacent crops.
    """
    forward = reader(np.ascontiguousarray(block[::-1, ::-1, 1:]))[::-1, ::-1]
    reverse = reader(np.ascontiguousarray(block[::-1, :, 16::-1]))[::-1, :]
    if forward.shape != valid.shape or reverse.shape != valid.shape:
        raise ValueError("Invalid reader shape")
    keep = valid & (block > 0).all(axis=2)
    if keep.sum() < 10:
        return 0.5 * (forward + reverse)
    difference = float(forward[keep].std()) - float(reverse[keep].std())
    weight = float(1 / (1 + np.exp(np.clip(-100 * difference, -60, 60))))
    return weight * forward + (1 - weight) * reverse


class InkCube:
    """Lazy voxel field. One result per integer voxel, independent of query order.

    reader(block) maps float32 raw intensities [H,W,17] to [H,W] probabilities.
    Only geometry computed from this crop selects the pixels rendered together.
    """

    def __init__(self, cube, radial, reader, *, face=False):
        if face and radial is not None:
            raise ValueError("Face selection compares both directions. Omit the radial hint.")
        self.face = face
        self.both = radial is None
        self.leaves = Leaves(cube, radial)
        self.reader = reader
        self.cache = {}
        self.calls = 0
        self.model_seconds = 0.0

    def sheet(self, k):
        if k not in self.cache:
            candidate = self.leaves.slab(4.0 * k, both=self.both)
            if candidate is None:
                self.cache[k] = None
            else:
                region, block, valid = candidate
                t0 = time.perf_counter()
                if self.face:
                    score = face_scores(self.reader, block, valid)
                elif self.both:
                    # Opposite normals exchange the left and right columns. Sample
                    # the same physical center despite the half-step reader offset.
                    forward = self.reader(np.ascontiguousarray(block[..., 1:]))
                    reverse = self.reader(np.ascontiguousarray(block[:, ::-1, 16::-1]))
                    if forward.shape != valid.shape or reverse.shape != valid.shape:
                        raise ValueError("Invalid reader shape")
                    score = 0.5 * (forward + reverse[:, ::-1])
                else:
                    score = self.reader(block)
                self.model_seconds += time.perf_counter() - t0
                self.calls += 2 if self.both else 1
                if score.shape != valid.shape or not np.isfinite(score).all():
                    raise ValueError("Invalid reader response")
                shift = np.array([r.start for r in region])
                self.cache[k] = (shift, score * valid)
        return self.cache[k]

    def voxels(self, loc):
        """Evaluate integer zyx voxel locations inside this crop."""
        if (
            loc.ndim != 2
            or loc.shape[1] != 3
            or loc.dtype.kind not in "ui"
            or (loc < 0).any()
            or (loc >= 256).any()
        ):
            raise ValueError("Expected N×3 integer voxel coordinates in [0,256)")
        rc, depth = self.leaves.coords(loc)
        g = depth / 4.0
        base = np.floor(g).astype(int)
        frac = g - base
        order = np.argsort(base, kind="stable")
        begin = np.flatnonzero(np.diff(base[order], prepend=-np.inf))
        val = np.zeros((len(loc), 2), dtype="f4")
        for lo, hi in zip(begin, np.r_[begin[1:], len(order)]):
            idx = order[lo:hi]
            k = int(base[idx[0]])
            for side in (0, 1):
                tile = self.sheet(k + side)
                if tile is None:
                    continue
                origin, image = tile
                val[idx, side] = ndi.map_coordinates(
                    image, (rc[idx] - origin).T, order=1, mode="constant"
                )
        return (val[:, 0] * (1 - frac) + val[:, 1] * frac).astype("f4")

    def at(self, x):
        """Trilinearly evaluate the dense output. Only needed sheets are rendered."""
        x = np.clip(np.asarray(x, dtype=float), 0.0, 255.0)
        if x.ndim != 2 or x.shape[1] != 3 or not np.isfinite(x).all():
            raise ValueError("Expected N×3 finite locations")
        a = np.floor(x).astype("i4")
        corners = np.indices((2, 2, 2)).reshape(3, -1).T
        points = np.minimum(255, a[:, None, :] + corners[None, :, :])
        delta = x[:, None, :] - a[:, None, :]
        weights = np.where(corners[None, :, :], delta, 1.0 - delta).prod(-1)
        addr = (points @ np.array([65536, 256, 1])).ravel()
        ids, jj = np.unique(addr, return_inverse=True)
        loc = np.column_stack([ids // 65536, ids // 256 % 256, ids % 256])
        v = self.voxels(loc)
        return np.sum(weights * v[jj.ravel()].reshape(len(x), 8), axis=1).astype("f4")

    def dense(self):
        """Predict all voxels, including the boundary. Output is float32 in z,y,x order."""
        slab = np.indices((8, 256, 256), dtype="i4").reshape(3, -1).T
        output = np.empty((256, 256, 256), dtype="f4")
        for z in range(0, 256, 8):
            output[z : z + 8] = self.voxels(slab).reshape(8, 256, 256)
            slab[:, 0] += 8
        return output


def main():
    from .ink_argus import reader

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cube", type=Path, help="256³ uint8 .npy in z,y,x order")
    p.add_argument("output", type=Path, help="New float32 .npy of the same shape")
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--axis-free", action="store_true", help="Average both sides using CT alone")
    mode.add_argument(
        "--radial",
        nargs=2,
        type=float,
        metavar=("DY", "DX"),
        help="Crop center minus umbilicus in y,x",
    )
    p.add_argument(
        "--weights", type=Path, required=True, help="Path to the pinned checkpoint"
    )
    p.add_argument("--fetch-weights", action="store_true")
    p.add_argument("--threads", type=int, default=2)
    p.add_argument("--fp32", action="store_true", help="Use float32 on CPUs without fast bfloat16")
    p.add_argument("--face", action="store_true", help="Experimental automatic direction with --axis-free")
    choice = p.add_mutually_exclusive_group()
    choice.add_argument("--reader-v3", action="store_true", help="Use original Reader V3")
    choice.add_argument("--reader-v4", action="store_true", help="Use original Reader V4")
    a = p.parse_args()
    if a.face and not a.axis_free:
        p.error("Use --face with --axis-free")
    if a.reader_v3:
        from .ink_reader_v3 import reader
    elif a.reader_v4:
        from .ink_reader_v4 import reader
    if a.output.exists():
        p.error("Use a new output file")
    raw = np.load(a.cube, allow_pickle=False)
    read = reader(a.weights, fetch=a.fetch_weights, threads=a.threads, fp32=a.fp32)
    start = time.perf_counter()
    field = InkCube(raw, None if a.axis_free else (0.0, *a.radial), read, face=a.face)
    scores = field.dense()
    with a.output.open("xb") as h:
        np.save(h, scores, allow_pickle=False)
    print(
        json.dumps(
            {
                "seconds": round(time.perf_counter() - start, 3),
                "reader_calls": field.calls,
                "reader_seconds": round(field.model_seconds, 3),
                "voxels": scores.size,
            }
        )
    )


if __name__ == "__main__":
    main()
