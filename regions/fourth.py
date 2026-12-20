"""Select further reference regions without access to CT samples or predictions."""
from pathlib import Path
import json
import re
import argparse
import numpy as np
from scroll_layers.volume import _request, _write
from scroll_layers.tifxyz import read_tifxyz
from scroll_layers.span import Guides
from scroll_layers.lattice import Lattice
from .regions import FILES, geometry, inspect, encode, sha, S3, ROOT, norm

SCANS = {
    "PHerc0172": ("20241024131839-7.910um-53keV-masked.zarr", 7.91, 4),
    "PHerc1667": ("20251217075048-2.399um-0.2m-78keV-masked.zarr", 2.399, 4),
    "PHercParis4": ("20260411134726-2.400um-0.2m-78keV-masked.zarr", 2.40, 4),
}
SIDE = 72


def candidates(shape, key, size=SIDE):
    return sorted((sha(f"assessment-04/{key}/{size}/{i}/{j}".encode()), i, j)
                  for i in range(0, shape[0]-size, 12) for j in range(0, shape[1]-size, 12))


def url(s):
    return f"{S3}{s}/volumes/{SCANS[s][0]}/0"


def get(s, link, cache, sizes, fetch=False, digests=None):
    """Check all four input files and reject unknown registrations and masks."""
    volume, um, _ = SCANS[s]
    identifier = volume.split("-")[0]
    suffix = f"-on-{identifier}-{um:g}um.tifxyz/"
    if not re.fullmatch(re.escape(s)+r"/segments/[A-Za-z0-9_-]+/mesh/[0-9]+"+re.escape(suffix), link):
        raise ValueError(f"Unexpected reference {link}")
    key = link.split("/")[-2]
    if set(sizes) != set(FILES) or any(type(v) is not int or v < 1 for v in sizes.values()):
        raise ValueError("Unexpected surface files")
    folder = cache/s/key
    files = {}
    for q in FILES:
        path = folder/q
        limit = 512_000 if q == "meta.json" else 18_000_000
        if sizes[q] > limit:
            raise ValueError("Size limit")
        if not path.is_file() and not fetch:
            raise FileNotFoundError(path)
        if path.is_file() and path.stat().st_size != sizes[q]:
            raise ValueError("Cached length changed")
        raw = path.read_bytes() if path.is_file() else _request(S3+link+q, sizes[q])
        if len(raw) != sizes[q] or (digests is not None and sha(raw) != digests[q]):
            raise ValueError("Reference content mismatch")
        if not path.is_file():
            _write(path, raw)
        files[q] = sha(raw)
    xyz, ok, doc = read_tifxyz(folder)
    if not np.allclose(doc["scale"], [.05, .05], atol=1e-8, rtol=0.):
        raise ValueError("Pitch mismatch")
    return xyz, ok, files


def region(s, key, xyz, ok, shape, used):
    _, um, _ = SCANS[s]
    for rank, (_, i, j) in enumerate(candidates(ok.shape, key), 1):
        block = np.s_[i:i+SIDE+1, j:j+SIDE+1]
        if not ok[block].all():
            continue
        p = xyz[block]
        lo, hi = p.min(axis=(0, 1)), p.max(axis=(0, 1))
        if (np.any(lo < 64.) or np.any(hi > np.asarray(shape)[::-1]-65.)
                or any(not np.any((lo > b+320) | (a > hi+320)) for a, b in used)):
            continue
        trial = geometry(p, shape)
        if not trial.good.all():
            continue
        # Apply the same area band in native voxels at both resolutions.
        if not 1_000_000 <= trial.area.sum() <= 3_800_000:
            continue
        dispersion = np.degrees(np.arccos(norm(trial.normals.mean((0, 1))).clip(0, 1)))
        if not 5. <= dispersion <= 55.:
            continue
        result = inspect(trial, 0, 0, SIDE, um, used)
        if result is None:
            continue
        rec, grid = result
        selection = list(range(0, SIDE+1, 12))
        try:
            g = Guides(selection, list(range(0, SIDE+1, 3)), grid[::12, ::3])
            sparse = Lattice(selection, selection, grid[::12, ::12])
        except ValueError:
            continue
        rec.update(source=key, volume_url=url(s), voxel_um=um, rank=rank, row=i, column=j)
        return rec, grid, dict(**g.record(), volume_url=url(s)), dict(**sparse.record(), volume_url=url(s))
    return None


def excluded(s):
    if s != "PHerc0172":
        return []
    old = json.loads((ROOT/"third/registration.json").read_bytes())[s]
    return [np.asarray(c["bbox_xyz"]) for c in old["chosen"].values()]


HASH = {
    "registration": "629acdcf330314cc21d7bcf27f6d557717ac7d4f847cc11056a9b2ed32566e18",
    "curves": "064ab3b771e672a31d9643e680a166b0f94e30fca74e4b775dd978e123964e76",
    "sparse": "5e3e49f9838e347ca33512c925480f93844b32139a4c7b94f97692136908a2fc",
}


def pinned(path, name):
    raw = path.read_bytes()
    if sha(raw) != HASH[name]:
        raise ValueError(f"Different {name} document")
    return json.loads(raw)


def selection(cache, fetch):
    spec = pinned(ROOT/"fourth-sites.json", "registration")
    targets, dense, sparse = {}, {}, {}
    for s, plan in spec.items():
        name, um, goal = SCANS[s]
        used = excluded(s)
        new, exhausted, seen = {}, set(), set()
        prefixes = [p.split("mesh/")[0] for p in plan["catalog"]]
        ordered = sorted(prefixes, key=lambda p: sha(("final-guide-v1/"+p).encode()))
        if (len(set(prefixes)) != len(ordered) or prefixes != ordered or plan["volume_url"] != url(s)):
            raise ValueError("Invalid source ordering or volume")
        if s == "PHerc0172":
            earlier = json.loads((ROOT/"third/registration.json").read_bytes())[s]
            if set(prefixes) & {x.split("mesh/")[0] for x in earlier["registered"]}:
                raise ValueError("Repeated primary segment")
        for cycle in range(goal):
            before = len(new)
            for path in plan["catalog"]:
                key = path.split("/")[-2]
                if key in exhausted:
                    continue
                metadata = plan["sources"][key]
                if metadata["path"] != path:
                    raise ValueError("Changed source path")
                seen.add(key)
                sizes = metadata["sizes"]
                if "mask.tif" in sizes or any(sizes[x] > 18_000_000 for x in ("x.tif", "y.tif", "z.tif")):
                    if metadata.get("skip") != "size_or_channels":
                        raise ValueError("Unrecorded skip")
                    exhausted.add(key)
                    continue
                p, valid, _ = get(s, path, cache, sizes, fetch, metadata["sha256"])
                result = region(s, key, p, valid, plan["shape"], used)
                if result is None:
                    exhausted.add(key)
                    continue
                rec, grid, g, h = result
                case = f"{s}-A{1+len(new)}"
                rec["cycle"] = cycle
                used.append(np.asarray(rec["bbox_xyz"]))
                new[case], targets[case], dense[case], sparse[case] = rec, grid, g, h
                if len(new) >= goal:
                    break
            if len(new) >= goal or before == len(new):
                break
        if new != plan["chosen"] or len(new) != goal or seen != set(plan["sources"]):
            raise ValueError("Region selection mismatch")
    if sha(encode(dense)) != HASH["curves"] or sha(encode(sparse)) != HASH["sparse"]:
        raise ValueError("Different sparse guides")
    return targets, dense, sparse


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("prepare", "lattice", "register"))
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--cache", type=Path, default=Path("cache"))
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--cases", nargs="+")
    args = parser.parse_args()
    if args.phase == "prepare":
        if args.cases:
            parser.error("--cases only applies to prediction")
        targets, curves, sparse = selection(args.out/"mesh", args.fetch)
        for k, data in (("curves", curves), ("sparse", sparse)):
            path = args.out/(k+".json")
            if not path.exists():
                _write(path, encode(data))
            pinned(path, k)
        print(f"Verified geometry and two guide layouts for {len(targets)} cases")
        return
    from .lattice import predict
    from bench.span_predict import predict as dense_predict
    style = "sparse" if args.phase == "lattice" else "curves"
    guides = pinned(args.out/(style+".json"), style)
    for case in args.cases or sorted(guides):
        doc = guides[case]
        out = args.out/args.phase/case
        if style == "sparse":
            info = predict(doc, args.cache, out, args.fetch)
        else:
            g = Guides(doc["rows"], doc["cols"], doc["xyz"])
            info = dense_predict(g, doc["volume_url"], args.cache, out, fetch=args.fetch, fit="register")
        print(case, info["array_sha256"]["solution"], flush=True)


if __name__ == "__main__":
    main()
