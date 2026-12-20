"""Geometry-only selection for sparse-guide TIFXYZ reconstruction experiments."""

import argparse
from dataclasses import dataclass
import hashlib
from io import BytesIO
import json
from pathlib import Path
import re
from scroll_layers.volume import _request, _write

import numpy as np
from scipy.spatial import cKDTree
import tifffile


ROOT = Path(__file__).resolve().parent
S3 = "https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/"
FILES = ("meta.json", "x.tif", "y.tif", "z.tif")
RULE = "sparse-guide-geometry-01"
STEP = 12
# Scroll, native volume, voxel size in micrometres, ZYX bounds, direct registration.
VOLUMES = {
    "PHerc0800": ("20250521135224", 8.640, (24298, 9867, 9867), True),
    "PHerc1203": ("20250820131727", 9.362, (18977, 6844, 6844), False),
    "PHerc0841": ("20250821151531", 9.366, (19400, 7703, 7703), True),
    "PHerc0009B": ("20250521125136", 8.640, (9598, 7837, 7837), True),
}
# Ordered allocation. A second window on a scroll must avoid the first.
TASKS = (
    ("0800-small", "PHerc0800", (60,)),
    ("1203-large", "PHerc1203", (96,)),
    ("1203-small", "PHerc1203", (60,)),
    ("0841-secondary", "PHerc0841", (96, 84, 60)),
    ("0009B-secondary", "PHerc0009B", (96, 84, 60)),
)


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def encode(obj):
    return (json.dumps(obj, indent=2, allow_nan=False, sort_keys=True)+"\n").encode()


def source_files(scroll, key, spec, cache, local, fetch):
    """The only possible requests are for the three coordinate TIFFs and metadata."""
    url = spec["url"]
    volume, um, _, direct = VOLUMES[scroll]
    if not re.fullmatch(r"[a-z0-9_-]+", key):
        raise ValueError("Invalid source key")
    if direct:
        pattern = re.escape(S3+scroll+"/segments/") + r"[a-z0-9_-]+/mesh/[0-9]+"
        pattern += re.escape(f"-on-{volume}-{um:g}um.tifxyz")
        if not re.fullmatch(pattern, url):
            raise ValueError(f"{key}: expected a registered TIFXYZ mesh")
    elif url != S3+scroll+"/segments/raw/"+key:
        raise ValueError(f"{key}: expected a raw TIFXYZ directory")
    total = 0
    data = {}
    for name in FILES:
        out = cache / scroll / key / name
        search = [out]
        for folder in local:
            search.extend((folder / key / name, folder / (scroll+"-"+name)))
        source = next((p for p in search if p.is_file()), None)
        remaining = spec["bytes"] - total
        if source is not None:
            if source.stat().st_size > remaining:
                raise ValueError(f"{source.name} exceeds declared size")
            raw = source.read_bytes()
        else:
            if not fetch:
                raise FileNotFoundError(f"{out} absent, add --fetch or --local")
            raw = _request(url+"/"+name, remaining)
        if len(raw) > remaining or sha(raw) != spec["sha256"][name]:
            raise ValueError(f"{key}/{name}: source digest or size mismatch")
        if source is None:
            out.parent.mkdir(parents=True, exist_ok=True)
            _write(out, raw)
        data[name] = raw
        total += len(raw)
    if total != spec["bytes"]:
        raise ValueError(f"{key}: unexpected total source bytes")
    return data


def coordinates(scroll, data):
    meta = json.loads(data["meta.json"])
    if (meta["format"] != "tifxyz" or len(meta["scale"]) != 2 or
            not np.allclose(meta["scale"], .05, rtol=0, atol=1e-8)):
        raise ValueError("Expected a pitch-20 TIFXYZ mesh")
    if not VOLUMES[scroll][3]:
        inferred = np.sqrt(meta["area_cm2"] / meta["area_vx2"]) * 10000.
        if abs(inferred - VOLUMES[scroll][1]) >= .001:
            raise ValueError("Inconsistent inferred raw mesh scale")
    xyz = np.stack([tifffile.imread(BytesIO(data[k+".tif"])) for k in "xyz"], -1)
    if xyz.ndim != 3 or xyz.dtype.kind != "f" or xyz.dtype.itemsize != 4:
        raise ValueError("Expected three float32 coordinate images")
    return xyz.astype(np.float64)


def norm(x):
    return np.linalg.norm(x, axis=-1)


def dot(a, b):
    return np.einsum("...i,...i->...", a, b)


@dataclass
class Surface:
    xyz: np.ndarray
    good: np.ndarray
    normals: np.ndarray
    area: np.ndarray
    jac: np.ndarray


def geometry(xyz, shape_zyx):
    """No missing vertices, no torn faces and no nonpositive corner Jacobians."""
    valid = np.all(np.isfinite(xyz) & (xyz > 0) & (xyz < np.array(shape_zyx[::-1])), -1)
    g = np.where(valid[..., None], xyz, 0.).astype(np.float64)
    good = valid[:-1, :-1] & valid[:-1, 1:] & valid[1:, :-1] & valid[1:, 1:]
    p, q, r, s = g[:-1, :-1], g[:-1, 1:], g[1:, :-1], g[1:, 1:]
    for delta in (p-q, p-r, r-s, q-s, p-s, q-r):
        d = norm(delta)
        good &= (d >= 8) & (d < 54)
    n = np.cross(q-p+s-r, r-p+s-q)
    n /= np.maximum(norm(n), 1e-12)[..., None]
    jac = np.minimum.reduce([dot(np.cross(u, v), n) for u in (q-p, s-r) for v in (r-p, s-q)])
    good &= jac > 20
    # Match the TIFXYZ writer's top-left to bottom-right triangulation.
    area = (norm(np.cross(q-p, s-p)) + norm(np.cross(s-p, r-p))) * .5
    return Surface(g, good, n, area, jac)


def box_sums(values, size):
    """Exact integer sums on masks, summed-area tables for the other channels."""
    pad = [(1, 0), (1, 0)] + [(0, 0)]*(values.ndim-2)
    a = np.pad(values.cumsum(0).cumsum(1), pad)
    return a[size:, size:] - a[size:, :-size] - a[:-size, size:] + a[:-size, :-size]


def options(surface, size, um, name, key):
    """One reproducible hash order. No tracing, intensity or residual criterion."""
    if min(surface.good.shape) < size:
        return []
    ok = box_sums(~surface.good, size) == 0
    area = box_sums(surface.area, size)*(um/10000.)**2
    ok &= (area >= 1.) & (area <= 5.)
    mean = box_sums(surface.normals, size)/(size*size)
    dispersion = np.degrees(np.arccos(norm(mean).clip(0, 1)))
    ok &= (dispersion >= 12) & (dispersion <= 55)
    return sorted((sha(f"{RULE}/{name}/{key}/{size}/{i}/{j}".encode()), int(i), int(j))
                  for i, j in np.argwhere(ok))


def separate(lo, hi, used):
    return all(np.any((lo > b+128) | (a > hi+128)) for a, b in used)


def inspect(surface, i, j, size, um, used):
    xyz = surface.xyz[i:i+size+1, j:j+size+1]
    lo, hi = xyz.min((0, 1)), xyz.max((0, 1))
    if not separate(lo, hi, used):
        return None
    sl = np.s_[i:i+size, j:j+size]
    n = surface.normals[sl]
    adjacent = min(dot(n[1:], n[:-1]).min(), dot(n[:, 1:], n[:, :-1]).min())
    if adjacent <= 0.:
        return None
    # A vertex on an unrelated part of the chart must not be within eight voxels.
    pairs = cKDTree(xyz.reshape(-1, 3)).query_pairs(8, output_type="ndarray")
    if pairs.size:
        rows, cols = np.divmod(pairs, size+1)
        if (abs(rows[:, 0]-rows[:, 1]) > 1).any() or (abs(cols[:, 0]-cols[:, 1]) > 1).any():
            return None
    area_cm2 = surface.area[sl].sum()*(um/10000.)**2
    dispersion = np.degrees(np.arccos(norm(n.mean((0, 1))).clip(0, 1)))
    desc = dict(row=i, column=j, cells_per_side=size, area_cm2=round(float(area_cm2), 8),
                bbox_xyz=[lo.tolist(), hi.tolist()], angular_dispersion_deg=round(float(dispersion), 5),
                max_adjacent_turn_deg=round(float(np.degrees(np.arccos(adjacent.clip(-1, 1)))), 5),
                min_corner_jacobian=round(float(surface.jac[sl].min()), 6),
                grid_sha256=sha(np.ascontiguousarray(xyz, dtype="<f4").tobytes()))
    return desc, xyz


def choose(surfaces, scroll, name, sizes, used):
    volume, um, _, direct = VOLUMES[scroll]
    order = sorted(surfaces, key=lambda k: sha(f"{RULE}/{name}/{k}".encode()))
    attempts = {}
    for size in sizes:
        if size % STEP:
            raise ValueError("Grid endpoint must be a guide")
        counts = attempts[str(size)] = {}
        for key in order:
            surface = surfaces[key]
            pool = options(surface, size, um, name, key)
            counts[key] = len(pool)
            for rank, (token, i, j) in enumerate(pool, 1):
                hit = inspect(surface, i, j, size, um, used)
                if hit is None:
                    continue
                desc, xyz = hit
                desc.update(scroll=scroll, volume=volume, voxel_um=um,
                            registration="direct" if direct else "inferred_from_raw_scale",
                            segment=key, hash_rank=rank, rank_sha256=token,
                            candidates_examined_by_source=attempts)
                return desc, xyz
    raise ValueError(f"No qualifying window for {name}")


def guides(case, xyz, col_step=3):
    """Only these sparse inputs belong on the reconstruction side."""
    if col_step <= 0 or (len(xyz)-1) % STEP or (xyz.shape[1]-1) % col_step:
        raise ValueError("Guide lattice must include the boundary")
    volume = case["volume"]
    energy = "116keV" if case["voxel_um"] == 8.64 else "113keV"
    name = f'{volume}-{case["voxel_um"]:.3f}um-1.2m-{energy}-masked.zarr'
    return dict(rows=list(range(0, len(xyz), STEP)), cols=list(range(0, xyz.shape[1], col_step)),
                xyz=xyz[::STEP, ::col_step].tolist(),
                volume_url=f'{S3}{case["scroll"]}/volumes/{name}')


def select(sources, cache, local, fetch):
    catalog = json.loads(sources)
    if set(catalog) != set(VOLUMES):
        raise ValueError("Incomplete scroll pool")
    if sum(s["bytes"] for group in catalog.values() for s in group.values()) > 10*1024**2:
        raise ValueError("Unexpected source size")
    report = dict(rule=RULE, sources_sha256=sha(sources), cases={})
    prompts, stress = {}, {}
    for scroll, specs in catalog.items():
        surfaces = {}
        for key, spec in specs.items():
            raw = source_files(scroll, key, spec, cache, local, fetch)
            surfaces[key] = geometry(coordinates(scroll, raw), VOLUMES[scroll][2])
        used = []
        for name, group, sizes in TASKS:
            if group != scroll:
                continue
            desc, xyz = choose(surfaces, scroll, name, sizes, used)
            used.append(np.asarray(desc["bbox_xyz"]))
            prompts[name] = guides(desc, xyz)
            stress[name] = guides(desc, xyz, 12)
            desc["guides_sha256"] = sha(encode(prompts[name]))
            desc["source_url"] = specs[desc["segment"]]["url"]
            report["cases"][name] = desc
    report["all_guides_sha256"] = sha(encode(prompts))
    report["stress_guides_sha256"] = sha(encode(stress))
    return report, prompts, stress


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=Path("cache/mesh"))
    parser.add_argument("--local", type=Path, action="append", default=[],
                        help="Directory holding segment/name or scroll-name coordinate files")
    parser.add_argument("--fetch", action="store_true", help="Download missing public mesh files only")
    parser.add_argument("--out", type=Path, required=True, help="New folder for selection and sparse inputs")
    parser.add_argument("--verify", type=Path, help="Check agreement with a saved selection.json")
    args = parser.parse_args()
    sources = (ROOT / "sources.json").read_bytes()
    report, prompts, stress = select(sources, args.cache, args.local, args.fetch)
    if args.verify and encode(report) != args.verify.read_bytes():
        raise ValueError("Selection differs from the supplied manifest")
    args.out.mkdir(parents=True, exist_ok=False)
    (args.out / "selection.json").write_bytes(encode(report))
    (args.out / "guides.json").write_bytes(encode(prompts))
    (args.out / "stress.json").write_bytes(encode(stress))
    for name, case in sorted(report["cases"].items()):
        print(name, case["segment"], case["row"], case["column"], case["cells_per_side"],
              case["area_cm2"], case["angular_dispersion_deg"])


if __name__ == "__main__":
    main()
