"""Replay the PHerc. 211 development strip from a native scan and published data."""

import argparse
import hashlib
import json
from pathlib import Path
import cv2
import numpy as np
from scipy import ndimage as ndi
import tifffile

from . import folio, folio_read, folio_transfer

# The public 20-voxel mesh supplies the simulated marks, including denser guidance
# around difficult bends. Only the two rows of selected XYZ enter the proposal.
COLUMNS = np.array(
    [
        6,
        25,
        44,
        63,
        82,
        93,
        95,
        97,
        101,
        120,
        122,
        124,
        126,
        139,
        159,
        171,
        173,
        175,
        178,
        183,
        185,
        187,
        197,
        216,
        235,
        254,
        273,
        292,
    ]
)
BOX = (2176, 2816, 4480, 4352)
ZS = np.arange(8608, 9025, 4)
COLS = np.arange(COLUMNS[0] * 5, COLUMNS[-1] * 5 + 1) / 5.0
MESH_HASH = [
    "f0e5b5ddffa853112e730f43b02693cff69f7abbef12b16068786735fd774a6d",
    "258708247c94bec01c4563e66e14f9689421e6ce1ee51f6d50c566267a188d4e",
    "f8dc5b4c3a7e54bc27945d002bc3f7a617ee6be76ff960bde1653da2550b42ca",
]
SCORES = {
    "argus_v3": (
        "20261117205746-argus-v3-tile384-stride192",
        "9f5cadb9153950781892ffccbb3f14f603567a9049f5d4674fd237660649456d",
    ),
    "reader_v4": (
        "20261128161652-reader-v4-tile384-stride192",
        "8848fb49558b85bf8581768aa78328e145fb11334763cdb55387750873d7ba6b",
    ),
    "s43_20k": (
        "20260814010243-ink9um-hybrid3d2d-s43-20k-tile128-stride64",
        "4a46962adb9e6ff3f9f3b2f234a4ccb3c83c954342266e3d8b4e1c86ef2a1141",
    ),
}
PREFIX = "PHerc0211-20261028201525-9.362um-1.2m-113keV-volume-20250821151803-"


def checked(path, digest):
    with path.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != digest:
            raise ValueError(path)
    return tifffile.imread(path)


def section(mesh, z, columns):
    a, b = mesh[:-1], mesh[1:]
    i, j = np.where((a[:, :, 2] > 0) & (a[:, :, 2] <= z) & (b[:, :, 2] > z))
    if len(j) != len(np.unique(j)):
        raise ValueError("Check ambiguous crossings")
    x, y = a[i, j], b[i, j]
    f = (float(z) - x[:, 2]) / (y[:, 2] - x[:, 2])
    q = np.full((mesh.shape[1], 3), np.nan)
    q[j, :2] = (x + f[:, None] * (y - x))[:, :2]
    q[j, 2] = i + f
    return np.stack([np.interp(columns, np.arange(len(q)), v) for v in q.T], -1)


def guides(mesh):
    xy = np.stack([section(mesh, z, COLUMNS)[:, :2] for z in ZS[[0, -1]]])
    return np.concatenate(
        [xy, np.broadcast_to(ZS[[0, -1]][:, None, None], (*xy.shape[:2], 1))], axis=2
    )


def solve(scan, xyz):
    w, g, pins, gaps = folio.initialize(scan, xyz, BOX)
    p, sign = folio.fit(w, g, pins)
    curves = folio_transfer.spline(xyz[:, :, :2] - w.lo, pins, len(g))
    return (
        {
            "cubic": folio.global_grid(w, curves),
            "loft": folio.global_grid(w, g),
            "folio": folio.global_grid(w, p),
        },
        pins,
        sign,
    )


def compare(ref, out, pins, columns=COLUMNS):
    dist = np.full(ref.shape[:2], np.nan)
    u = dist.copy()
    for i, (l, h) in enumerate(zip(columns, columns[1:])):
        start, stop = pins[i : i + 2]
        ix = slice((l - COLUMNS[0]) * 5 + int(i != 0), (h - COLUMNS[0]) * 5 + 1)
        for k, r in enumerate(ref):
            p = out[k, start : stop + 1, :2].astype(float)
            a = p[:-1]
            t = p[1:] - a
            d = r[ix, None, :2] - a[None]
            f = np.clip((d * t).sum(-1) / np.maximum((t * t).sum(-1), 1.0e-6), 0.0, 1.0)
            mag = ((d - f[..., None] * t) ** 2).sum(-1)
            j = np.nan_to_num(mag, nan=np.inf).argmin(-1)
            m = np.arange(len(j))
            dist[k, ix] = np.sqrt(mag[m, j])
            u[k, ix] = start + j + f[m, j]
    valid = np.isfinite(ref).all(-1)
    dz = np.minimum(ZS[-1] - ZS, ZS - ZS[0])[:, None]
    ds = np.min(abs(COLS[:, None] - columns[None, :]), axis=1) * 20.0
    far = valid & (np.hypot(dz, ds) > 24)
    return (
        dict(
            grid=folio.inspect(out),
            all=folio_transfer.summary(dist, valid),
            unmarked=folio_transfer.summary(dist, far),
        ),
        u,
        dist,
    )


def interp(img, v, u):
    y, x = np.broadcast_arrays(v, u)
    coords = [np.nan_to_num(y), np.nan_to_num(x)]
    return ndi.map_coordinates(img, coords, order=1, mode="nearest", output=np.float32)


def ink_metrics(ref, u, dist, prediction, images):
    margin = (ZS - ZS[0])[:, None]
    ok = np.isfinite(ref).all(-1) & (margin >= 40) & (margin <= ZS[-1] - ZS[0] - 40)
    ok &= (COLS >= COLUMNS[0] + 2) & (COLS <= COLUMNS[-1] - 2)
    a = interp(prediction, margin, 4 * u)
    report = {}
    for name, img in images.items():
        b = interp(img, 20 * ref[:, :, 2] - 0.5, 20 * COLS - 0.5) / 255.0

        def score(t):
            return dict(n=int(t.sum()), correlation=float(np.corrcoef(a[t], b[t])[0, 1]))

        report[name] = dict(
            overall=score(ok), near=score(ok & (dist <= 4)), far=score(ok & (dist > 4))
        )
    return report


def main():
    from .ink_region import source

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("scan", type=Path)
    p.add_argument("segment", type=Path, help="Local copy of the public PHerc. 211 segment")
    p.add_argument("output", type=Path, help="New directory for marks and surface")
    p.add_argument(
        "--weights", type=Path, help="Also measure ink correlation with this Argus v3 checkpoint"
    )
    p.add_argument("--fetch-weights", action="store_true")
    args = p.parse_args()
    cv2.setNumThreads(1)
    if args.output.exists():
        p.error("Use a new folder")
    root = args.segment / "mesh" / "20261028201525-on-20250821151803-9.362um.tifxyz"
    mesh = np.stack([checked(root / (c + ".tif"), h) for c, h in zip("xyz", MESH_HASH)], -1)
    xyz = guides(mesh)
    raw = source(args.scan)
    grids, pins, sign = solve(raw, xyz)
    args.output.mkdir(parents=True, exist_ok=False)
    np.savetxt(args.output / "marks.csv", xyz.transpose(1, 0, 2).reshape(-1, 6), delimiter=",")
    folio.export(
        args.output / "strip.tifxyz",
        grids["folio"],
        "20250821151803",
        dict(mark_columns=pins.tolist(), edge_side=int(sign)),
    )
    ref = np.stack([section(mesh, z, COLS) for z in ZS])
    if args.weights:
        from .ink_argus import reader

        net = reader(args.weights, fetch=args.fetch_weights, threads=1)
        images = {
            k: checked(args.segment / "ink-detection" / (PREFIX + suffix + ".tif"), h)
            for k, (suffix, h) in SCORES.items()
        }
    for name, pred in grids.items():
        report, u, d = compare(ref, pred, pins)
        if args.weights:
            x = folio_read.layers(raw, pred)
            report["input_sha256"] = hashlib.sha256(np.ascontiguousarray(x)).hexdigest()
            score = folio_read.predict(x, net)
            report["ink"] = ink_metrics(ref, u, d, score, images)
        print(json.dumps(dict(method=name, **report), allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
