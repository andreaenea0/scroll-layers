# SPDX-License-Identifier: MIT
"""Can a chain of accurate full cells connect a distant prediction to its mark?"""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
from . import one_point_eval as test, point_patch

METHODS = ["joint", "point_patch"]


def both(ref, raw, seed, controls):
    """Use the original One Point grow function and retain the omitted center rows."""
    local = point_patch.patch(raw)
    full, axes = local
    _, order = test.rays(controls, seed)
    if order != axes[[0, 2, 1]].tolist():
        raise ValueError("Check projection axes")
    x = np.arange(8, 137, 4)
    z = np.arange(8, 137, 2)
    features = ref.features(raw.transpose(axes), x, z)
    joint = ref.grow(features, 16, 72, 32, "joint")
    cols, rows = np.meshgrid(x, z)
    xyz = np.stack((rows, joint, cols), axis=-1)[..., np.argsort(axes)]
    # Match the original operation order even for tiny subvoxel coordinates.
    pair = np.stack((xyz, full[:, ::2]), axis=2) - 72 + seed
    # Independent parity check for every Joint row used in the original benchmark.
    old = pair[abs(z - 72) >= 16, :, 0].reshape(-1, 3)
    if not np.array_equal(old, controls[:, 2]):
        raise ValueError("Joint disagrees with the original away positions")
    return pair[::2]


def samples(mesh):
    a, b = mesh[:-1, :-1], mesh[1:, :-1]
    c, d = mesh[1:, 1:], mesh[:-1, 1:]
    corners = np.stack((a, b, c, d), axis=2)
    edges = np.roll(corners, -1, axis=2)
    lengths = np.linalg.norm(corners - edges, axis=-1).max(2)
    probes = np.concatenate((corners, (corners + edges) / 2, ((a + c) / 2)[:, :, None]), 2)
    return probes, lengths


def connected(ok, score):
    """Count scored quads with a side-connected path of passing quads to the center."""
    labels, _ = ndi.label(ok)
    near = labels[15:17, 15:17]
    attached = (labels > 0) & np.isin(labels, near)
    largest = np.bincount(labels[score & ok], minlength=2)[1:].max()
    return dict(passing=int((ok & score).sum()), connected=int((score & attached).sum()),
                largest=int(largest), touches=bool(near.any()))


def measure(ref, image, labels, seed, controls):
    raw = image[tuple(slice(i - 72, i + 73) for i in seed)]
    y = labels[tuple(slice(i - 76, i + 77) for i in seed)]
    mesh = both(ref, raw, seed, controls)
    probes, edges = samples(mesh)
    samples_in_box = probes + (76 - seed)
    address = np.rint(probes).astype(int) + (76 - seed)
    if np.any((address < 0) | (address >= len(y))) or y[76, 76, 76] != 1:
        raise ValueError("Check label crop and seed")
    known = (y[tuple(np.moveaxis(address, -1, 0))] != 2).all(2)
    # Use exactly the control-defined denominator of One Point.
    ctr = test.cells(np.concatenate([controls, controls[:, 2:]], axis=1))
    address = np.rint(ctr[..., :3, :]).astype(int) + (76 - seed)
    support = (y[tuple(np.moveaxis(address, -1, 0))] != 2).all((1, 2))
    fixed = np.zeros((32, 32), bool)
    fixed[np.r_[0:12, 20:32]] = support.reshape(24, 32)
    values = {}
    for graph in ("all", "26", "6"):
        use = y == 1
        if graph != "all":
            components, _ = ndi.label(use, structure=ndi.generate_binary_structure(3, 3 if graph == "26" else 1))
            use = components == components[76, 76, 76]
        tree = cKDTree(np.argwhere(use))
        dist = tree.query(samples_in_box)[0].max(axis=2)
        ok = (dist <= 2) & known & (edges <= 6)
        values[graph] = [connected(ok[..., j], fixed) for j in range(len(METHODS))]
    return dict(n=int(fixed.sum()), results=values)


def combine(rows):
    if not rows:
        raise ValueError("No eligible crops")
    total = sum(r["n"] for r in rows)
    out = {}
    for graph in ("all", "26", "6"):
        out[graph] = {}
        for key in ("passing", "connected", "largest", "touches"):
            x = np.array([[int(v[key]) for v in r["results"][graph]] for r in rows])
            diff = x[:, 1] - x[:, 0]
            vals = dict(counts=x.sum(0).tolist(), wins=int((diff > 0).sum()),
                        ties=int((diff == 0).sum()), losses=int((diff < 0).sum()))
            if key != "touches":
                vals["equal_crop_difference"] = float(np.mean(diff / [r["n"] for r in rows]))
            out[graph][key] = vals
    return dict(n=total, crops=len(rows), methods=METHODS, results=out)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("reference", type=Path)
    p.add_argument("cache", type=Path)
    args = p.parse_args()
    ref, manifests = test.load_reference(args.reference)
    for group, files in manifests.items():
        rows = []
        for cube, pins in sorted(files.items()):
            ct, labels = test.read_pair(args.cache, cube, pins)
            if group == "second" and (ct.shape != (320,) * 3 or ct.shape != labels.shape):
                continue
            seed = ref.choose(labels)
            if seed is not None:
                rows.append(measure(ref, ct, labels, seed, ref.predict(ct, seed)))
        result = combine(rows)
        expected = {"first": [4385, 5847], "second": [4942, 7057]}[group]
        if (result["n"] != test.EXPECTED[group][3][0]
                or result["results"]["all"]["passing"]["counts"] != expected):
            raise ValueError("Check full inputs against the original aggregate")
        print(group, json.dumps(result, allow_nan=False))


if __name__ == "__main__":
    main()
