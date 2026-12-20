"""A new geometry-only ATLAS cohort, away from 655 previously scored starts.

No CT intensities, model confidences or error labels enter selection.
The prefix for hash ranking, the minimum separation, the screen bounds
and the quota are fixed before executing the tracers.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from . import development, extra, metric, sources
from scroll_layers.volume import blocks_for, PublicScan


ROOT = Path(__file__).resolve().parents[1]
CANDIDATES = 96
LIMIT = 20
SEPARATION = 960.
GUIDE_MARGIN = 384.


def rank(key):
    return hashlib.sha256(("separated-v1/"+key).encode("ascii")).digest()


def position(key):
    sources._scroll(key)
    return np.array([int(t[1:]) for t in key.split("-")[1:]])


def previous(cache):
    # The pinned protocol verifies both upstream files. Only sites are used.
    doc = sources.protocol(cache)[0]
    more = json.loads((cache/"external.json").read_bytes())
    extra.validate(more)
    prior = dict(doc["starts"], **more)
    if len(prior) != 655 or {sources._scroll(k) for k in prior} & set(doc["train_scrolls"]):
        raise ValueError("Unexpected sites in previous measurements")
    return prior


def guides():
    out = {}
    base = ROOT/"regions"
    for r in json.loads((base/"first/selection.json").read_bytes())["cases"].values():
        out.setdefault(r["scroll"], []).append(np.array(r["bbox_xyz"]))
    for path in ["second/registration-plan.json", "third/registration.json", "fourth-sites.json"]:
        for s, group in json.loads((base/path).read_bytes()).items():
            for r in group["chosen"].values():
                out.setdefault(s, []).append(np.array(r["bbox_xyz"]))
    return out


class Region:
    def __init__(self, names, old, scan, boxes):
        self.keys = set(names)
        self.volume = old[names[0]]["volume_url"]
        if any(old[k]["volume_url"] != self.volume for k in names):
            raise ValueError("Unexpected mix of native acquisitions")
        self.shape = scan.shape
        self.boxes = boxes
        self.xyz = np.stack([position(k) for k in names])
        self.centers = np.stack([old[k]["seed"][3] for k in names])
        self.blocks = set()
        self.by_id = {}
        for k in names:
            self.blocks.update(self.window(old[k]))

    def window(self, site):
        return set(blocks_for(site["seed"], site["advance"], self.shape))

    @staticmethod
    def separate(x, cloud):
        return (np.min(np.linalg.norm(x-cloud, axis=1)) >= SEPARATION
                and not (cloud//1024 == x//1024).all(1).any())

    def accept(self, key, site):
        center = np.array(site["seed"][3])
        if (key in self.keys or site["volume_url"] != self.volume or
                not self.separate(center, self.centers) or not self.separate(position(key), self.xyz)):
            return False
        if any(not np.any((center < a-GUIDE_MARGIN) | (center > b+GUIDE_MARGIN))
               for a, b in self.boxes):
            return False
        blocks = self.window(site)
        if not blocks or self.blocks.intersection(blocks):
            return False
        self.xyz = np.vstack((self.xyz, position(key)))
        self.centers = np.vstack((self.centers, center))
        self.keys.add(key)
        self.blocks.update(blocks)
        self.by_id[key] = site
        return True


def regions(cache, fetch):
    old = previous(cache)
    out, boxes = {}, guides()
    for scroll in sorted(set(map(sources._scroll, old))):
        names = sorted(k for k in old if sources._scroll(k) == scroll)
        scan = PublicScan(old[names[0]]["volume_url"], cache, fetch=fetch)
        out[scroll] = Region(names, old, scan, boxes.get(scroll, []))
    return out


def select(cache, *, fetch=False):
    """Filter by spatial ID, rank, check the reference band and separate windows."""
    areas = regions(cache, fetch)
    files, pool, wanted = {}, {s: {} for s in areas}, {}
    parquet = sources._parquet()
    for name, spec in sources._SHARDS.items():
        path = files[name] = sources._obtain(cache, spec, fetch)
        with parquet.ParquetFile(path) as reader:
            ids = reader.read(columns=["id"]).to_pydict()["id"]
        for row, key in enumerate(ids):
            scroll = sources._scroll(key)
            if scroll not in areas:
                continue
            region = areas[scroll]
            if key in pool[scroll]:
                raise ValueError("Duplicate ATLAS key")
            if region.separate(position(key), region.xyz):
                pool[scroll][key] = (name, row)

    for ids in pool.values():
        for key in sorted(ids, key=rank)[:CANDIDATES]:
            name, row = ids[key]
            wanted.setdefault(name, {})[row] = key

    possible = {}
    for name, targets in sorted(wanted.items()):
        for row, key, url, grid in sources._patches(files[name], targets):
            site = development._geometry(grid, key)
            if site is None:
                continue
            g = metric.orient(grid, site["heading"])
            try:
                metric._band(g, metric._valid_faces(g, 2), site)
            except ValueError:
                continue
            site.update(grid_sha256=sources._grid_hash(grid), scroll=sources._scroll(key),
                        atlas_row=row, atlas_parquet=name, volume_url=url)
            possible[key] = site
    result = {}
    for key in sorted(possible, key=rank):
        region = areas[sources._scroll(key)]
        if len(region.by_id) < LIMIT and region.accept(key, possible[key]):
            result[key] = possible[key]
    return result


def confirm(cache, starts):
    areas = regions(cache, False)
    for k in sorted(starts, key=rank):
        region = areas[sources._scroll(k)]
        if len(region.by_id) >= LIMIT or not region.accept(k, starts[k]):
            raise ValueError("A start conflicts with an earlier CT window or exceeds its quota")
    return {s: len(r.by_id) for s, r in areas.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--prepare", action="store_true", help="also save verified reference grids")
    args = parser.parse_args()
    sites = select(args.cache, fetch=args.fetch)
    counts = confirm(args.cache, sites)
    if not sites or len(sites) != sum(counts.values()):
        raise ValueError("Invalid cohort")
    if args.prepare:
        sources.prepare(args.cache, sites, fetch=args.fetch)
    summary = dict(counts=counts, starts=len(sites), sites_sha256=extra.digest(sites),
                   prompts_sha256=extra.digest(sources.prompts(sites)),
                   source=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    for name, record in (("reserve", sites), ("reserve-selection", summary)):
        path = args.cache/(name+".json")
        if path.exists():
            if json.loads(path.read_bytes()) != record:
                raise ValueError("Incompatible selection")
        else:
            with sources._output(path) as out:
                out.write(extra.encode(record)+b"\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
