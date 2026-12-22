# SPDX-License-Identifier: MIT
"""Use the Ink Window detector on fixed coarse boxes of the PHerc. 211 strip."""
import argparse, hashlib, json
from pathlib import Path
import numpy as np
from scipy import ndimage as ndi

from . import ink_window as w, ink_box as box, read_one, folio_211 as f, folio_inputs as inputs
from .bridge import Bridge

COLUMNS = (120, 330, 490, 700, 780, 940, 1120, 1300)
LOWS = np.array(
    [
        [8576, 3072, 3200],
        [8576, 3584, 3712],
        [8576, 3968, 3840],
        [8576, 3776, 3008],
        [8576, 3712, 2688],
        [8576, 3456, 2496],
        [8576, 3072, 3072],
        [8576, 3392, 3648],
    ]
)


def references(mesh, images):
    ref = np.stack([f.section(mesh, z, f.COLS) for z in f.ZS])
    xyz = ref.copy()
    xyz[..., 2] = f.ZS[:, None]
    normals = np.zeros_like(xyz)
    dy = xyz[2:, 1:-1] - xyz[:-2, 1:-1]
    dx = xyz[1:-1, 2:] - xyz[1:-1, :-2]
    normals[1:-1, 1:-1] = np.cross(dx, dy)
    norm = np.linalg.norm(normals, axis=-1)
    good = (norm > 1.0e-10) & np.isfinite(norm)
    normals[good] /= norm[good, None]
    normals[~good] = np.nan
    maps = {k: f.interp(v, 20 * ref[:, :, 2] - 0.5, 20 * f.COLS - 0.5) / 255.0 for k, v in images.items()}
    for j, low in zip(COLUMNS, LOWS):
        center = xyz[52, j]
        expected = np.floor(center[::-1] / 64).astype(int) * 64 - 192
        if not np.array_equal(expected, low) or center[2] != 8816:
            raise ValueError("Check cell")
        dist = np.linalg.norm(xyz - np.rint(center), axis=-1)
        primary = (dist <= 160) & (np.abs(np.arange(len(f.COLS)) - j) <= 60)
        inside = ((xyz[..., ::-1] - low >= 16) & (xyz[..., ::-1] - low <= 431)).all(-1)
        if (primary & ~inside).any() or not primary.any():
            raise ValueError("Check neighborhood")
        yield (xyz[inside], normals[inside], primary[inside], {k: v[inside] for k, v in maps.items()})


def correlation(a, b, empty=None):
    if len(a) < 2 or np.std(a) == 0 or np.std(b) == 0:
        return empty
    return float(np.corrcoef(a, b)[0, 1])


def measure(ref, low, grid, mask, prob):
    xyz, normals, primary, maps = ref
    ok = np.isfinite(grid).all(-1)
    sheet = np.where(ok[..., None], (grid + low)[..., ::-1], -1).astype("<f4")
    valid = np.isfinite(normals).all(-1)
    accept = np.zeros(len(primary), bool)
    readable = accept.copy()
    scores = np.zeros(len(primary))
    with Bridge(xyz[valid], normals[valid]) as b:
        b.add(sheet, ok, pitch=2.0)
        accepted = b.accepted(unsigned=True)
        accept[valid] = accepted
        coords = np.stack([b.hits[t][accepted] for t in ("v", "u")]) * 2
        readable[accept] = (
            ndi.map_coordinates(mask.astype("f"), coords, order=1, mode="constant") > 0.99999
        )
        scores[accept] = ndi.map_coordinates(prob, coords, order=1, mode="constant")
        scores[~readable] = 0.0
    use = readable & primary
    corr = {
        k: dict(
            on_support=correlation(scores[use], v[use]) if use.sum() >= 100 else None,
            full=correlation(scores[primary], v[primary], 0.0),
        )
        for k, v in maps.items()
    }
    return (
        dict(
            hits=int((primary & accept).sum()),
            all_hits=int(accept.sum()),
            readable=int(use.sum()),
            maps=corr,
            digest_xyz=hashlib.sha256(sheet.tobytes()).hexdigest(),
        ),
        accept,
    )


def evaluate(i, ref, folder):
    xyz, normals, primary, maps = ref
    decision = w.select(folder)
    choice = dict(selected=decision["order"][0] if decision["order"] else None, **decision["controls"])
    union = np.zeros(len(primary), bool)
    results = {}
    for d in dict.fromkeys([*choice.values(), *decision["shortlist"]]):
        if d is None:
            continue
        output, hit = measure(ref, LOWS[i], *w.lookup(folder, d))
        if d in decision["shortlist"]:
            union |= hit
        results[d] = output
    return dict(
        column=COLUMNS[i],
        sites=int(primary.sum()),
        all_sites=len(xyz),
        normal_missing=int((primary & ~np.isfinite(normals).all(-1)).sum()),
        union_hits=int((union & primary).sum()),
        all_union_hits=int(union.sum()),
        choices=choice,
        shortlist=decision["shortlist"],
        scores=results,
        order=decision["order"],
        failures=sum("failure" in u for u in decision["trials"]),
    )


def compute(low, get, model, folder):
    starts = box.corners(low // 64 + 3, low + 448)
    obj, tensor = w.features(starts, get)
    for d in w.OFFSETS:
        v = w.build(obj, tensor, get, None, model, folder, d)
        print(d, v.get("rank_score", v.get("failure")), flush=True)
    return w.report(folder, obj, "20250821151803")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--column", type=int, choices=COLUMNS)
    a = p.parse_args()
    from .ink_tiles import readcube

    root = a.cache / "PHerc0211"

    def source(key, h):
        path = root / key
        inputs.get(path, key, a.fetch, digest=h)
        return f.checked(path, h)

    mesh = np.stack(
        [source(inputs.SEGMENT + inputs.GRID + k + ".tif", h) for k, h in zip("xyz", f.MESH_HASH)], -1
    )
    images = {
        k: source(inputs.SEGMENT + "ink-detection/" + f.PREFIX + suffix + ".tif", h)
        for k, (suffix, h) in f.SCORES.items()
    }

    class Scan:
        shape = np.array([19416, 7948, 7948])

        def read(self, s, key):
            if s != "raw":
                raise ValueError("Expected raw CT")
            remote = inputs.VOLUME + key
            return inputs.get(root / remote, remote, a.fetch, size=128**3)

    scan = Scan()

    def get(o):
        return readcube(scan, o)

    model = read_one.load_reader("v3", a.cache, a.fetch, 1)
    for i, ref in enumerate(references(mesh, images)):
        if a.column is not None and a.column != COLUMNS[i]:
            continue
        folder = a.out / str(COLUMNS[i])
        folder.mkdir(parents=True, exist_ok=False)
        compute(LOWS[i], get, model, folder)
        report = evaluate(i, ref, folder)
        print(json.dumps(report, allow_nan=False), flush=True)
        (folder / "metrics.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
