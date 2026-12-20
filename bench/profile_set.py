"""Fixed masks, files and placement rules for the profile-matching replication."""

import hashlib
import json
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from bench.dense_cases import DIGEST, Corpus, fingerprint
from scroll_layers.tifxyz import read_tifxyz
from scroll_layers.volume import _HOST, _request, _write

FILES_SHA = "25a3ceab9533a141dabc83a187af996230ba6b52d473aa053470a907072e3de0"
PLACEMENTS = "e0dc654dbac20785e99cae5c40ae53c86e44d38cf2a2012cac404fb81bf1b7d3"
FINE = "9b09d3cd0d49d103a45cc20cc229b58cc252bd9a556ea3015b4814934f757cab"
SOURCE = [
    "PHerc0814/segments/20250928235953-auto_grown_20250928235953722/mesh/20250928235953-on-20250804134230-9.362um.tifxyz",
    "PHerc0814/segments/20250929040153-auto_grown_20250929040153260/mesh/20250929040153-on-20250804134230-9.362um.tifxyz",
    "PHerc0814/segments/20250930083742-auto_grown_20250930083742882/mesh/20250930083742-on-20250804134230-9.362um.tifxyz",
    "PHerc0814/segments/20251001060526-auto_grown_20251001060526760/mesh/20251001060526-on-20250804134230-9.362um.tifxyz",
    "PHerc0814/segments/20260225160055-auto_grown_20260225160055913/mesh/20260225160055-on-20250804134230-9.362um.tifxyz",
    "PHerc0814/segments/20260226000000-46527_2um_try2/mesh/20260226000000-on-20250804134230-9.362um.tifxyz",
    "PHerc0814/segments/20260226110425-auto_grown_20260226110425097_abf/mesh/20260226110425-on-20250804134230-9.362um.tifxyz",
]
TARGETS = {
    "PHerc0211-20250821151803": [
        "PHerc0211/segments/20261028201525-crop1711-lines123-v9/mesh/20261028201525-on-20250821151803-9.362um.tifxyz"
    ],
    "PHerc0800-20250521135224": [
        "PHerc0800/segments/20251028222030-auto_grown_20251028222030940/mesh/20251028222030-on-20250521135224-8.64um.tifxyz",
        "PHerc0800/segments/20251028213516-auto_grown_20251028213516907/mesh/20251028213516-on-20250521135224-8.64um.tifxyz",
        "PHerc0800/segments/20251028220042-auto_grown_20251028220042762/mesh/20251028220042-on-20250521135224-8.64um.tifxyz",
        "PHerc0800/segments/20251028220955-auto_grown_20251028220955262/mesh/20251028220955-on-20250521135224-8.64um.tifxyz",
        "PHerc0800/segments/20251028225813-auto_grown_20251028225813045/mesh/20251028225813-on-20250521135224-8.64um.tifxyz",
        "PHerc0800/segments/20251029010146-auto_grown_20251029010146642/mesh/20251029010146-on-20250521135224-8.64um.tifxyz",
    ],
    "PHerc0841-20250821151531": [
        "PHerc0841/segments/20260220213127-w00/mesh/20260220213127-on-20250821151531-9.366um.tifxyz"
    ],
    "PHerc0306B-20250521133212": [
        "PHerc0306B/segments/20261028110559-w074own_touchup_V5Rc/mesh/20261028110559-on-20250521133212-8.64um.tifxyz"
    ],
    "PHerc0343-20250521140437": [
        "PHerc0343/segments/20261007213123-concat_w047-w048_R5B2_z9500-11000/mesh/20261007213123-on-20250521140437-8.64um.tifxyz"
    ],
    "PHerc1447-20250521151220": [
        "PHerc1447/segments/20250502184201-auto_grown_20250502163549332/mesh/20250502184201-on-20250521151220-8.64um.tifxyz",
        "PHerc1447/segments/20260928183144-w060/mesh/20260928183144-on-20250521151220-8.64um.tifxyz",
        "PHerc1447/segments/20260928183143-w058/mesh/20260928183143-on-20250521151220-8.64um.tifxyz",
        "PHerc1447/segments/20260928183145-w062/mesh/20260928183145-on-20250521151220-8.64um.tifxyz",
    ],
}


def coarse_inputs(cache, fetch=False):
    data = Path(__file__).with_name("profile-files.json").read_bytes()
    if hashlib.sha256(data).hexdigest() != FILES_SHA:
        raise ValueError("Check file pins")
    inputs = json.loads(data)
    meshes = {}
    for k, files in inputs.items():
        dest = Path(cache) / k
        if (dest / "mask.tif").exists():
            raise ValueError("Unexpected additional mask")
        for part, (n, digest) in files.items():
            f = dest / part
            if not f.exists() and not fetch:
                raise FileNotFoundError(f)
            raw = f.read_bytes() if f.exists() else _request(f"https://{_HOST}/{k}/{part}", n)
            if len(raw) != n or hashlib.sha256(raw).hexdigest() != digest:
                raise ValueError(k + "/" + part)
            if not f.exists():
                _write(f, raw)
        p, m, meta = read_tifxyz(dest)
        if not np.allclose(meta["scale"], 0.05, atol=1.0e-7, rtol=0):
            raise ValueError("Expected 20-voxel pitch")
        meshes[k] = p, m
    return meshes


def interior(m):
    lab, n = ndi.label(~m, np.ones((3, 3), int))
    for j, box in enumerate(ndi.find_objects(lab), 1):
        if any(s.start == 0 or s.stop == d for s, d in zip(box, m.shape)):
            continue
        yield box, lab[box] == j


def shapes(meshes):
    masks = {}
    for i, src in enumerate(SOURCE):
        m = meshes[src][1]
        for j, (_, gap) in enumerate(interior(m)):
            masks[f"{i:02}-{j:02}"] = gap
    return masks


def place(meshes, paths, masks, seed):
    rng = np.random.default_rng(seed)
    dst = [meshes[p] for p in paths]
    sums = [np.pad((~m).astype("i4"), ((1, 0), (1, 0))).cumsum(0).cumsum(1) for _, m in dst]
    placed = []
    boxes = []
    for mid in sorted(masks, key=lambda t: (-int(masks[t].sum()), t)):
        m = np.pad(masks[mid], 3)
        h, w = m.shape
        for k in rng.permutation(len(dst)):
            s = sums[k]
            if h >= s.shape[0] or w >= s.shape[1]:
                continue
            y, x = np.where((s[h:, w:] + s[:-h, :-w]) == (s[h:, :-w] + s[:-h, w:]))
            if not len(x):
                continue
            for cand in rng.permutation(len(x))[:1500]:
                r, c = int(y[cand]), int(x[cand])
                ref = dst[k][0][r : r + h, c : c + w]
                lo, hi = ref.min((0, 1)), ref.max((0, 1))
                if any(np.all((a <= hi) & (lo <= b)) for a, b in boxes):
                    continue
                boxes.append((lo, hi))
                placed.append(dict(mask=mid, index=int(k), r=r, c=c, points=int(m.sum())))
                break
            else:
                continue
            break
    return placed


def coarse_plan(meshes):
    masks = shapes(meshes)
    plan = {}
    for i, key in enumerate(sorted(TARGETS)):
        plan[key] = place(meshes, TARGETS[key], masks, 122100 + i)
    if len(masks) != 100 or fingerprint(plan) != PLACEMENTS:
        raise ValueError("Coarse selection changed")
    return masks, plan


def coarse_tiles(cache, fetch):
    meshes = coarse_inputs(cache, fetch)
    masks, layout = coarse_plan(meshes)
    for scan, sites in layout.items():
        for t in sites:
            ref = meshes[TARGETS[scan][t["index"]]][0]
            m = np.pad(masks[t["mask"]], 3)
            r, c = t["r"], t["c"]
            yield scan, t["mask"], ref[r : r + m.shape[0], c : c + m.shape[1]].copy(), m


def fine_plan(desk):
    previous = desk.plan(55)
    large = desk.subset(107, 6, previous)
    if fingerprint(large) != DIGEST[107]:
        raise ValueError("Earlier large selection changed")
    chosen = desk.subset(89, 20, previous + large)
    if fingerprint(chosen) != FINE:
        raise ValueError("Fine selection changed")
    return chosen


def fine_tiles(cache, fetch):
    desk = Corpus(cache, fetch)
    for item, start, end, ref in desk.tiles(fine_plan(desk)):
        ct = desk.block(item["scan"], start, end)
        m = np.zeros(ref.shape[:2], bool)
        m[13:76, 13:76] = True
        yield item["scroll"], item["hash"], ref, m, ct, start
