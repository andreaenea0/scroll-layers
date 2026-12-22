# SPDX-License-Identifier: MIT
"""Same public HTC682 normal rays for a predicted surface from either tracer.
The two third-party implementations and the WSM checkpoint are external.
See core-peel.md for the pinned sources and the preprocessing convention.
"""
from pathlib import Path
import argparse, hashlib, time, json
import numpy as np
from . import ink_phase as phase, ink_phase_testbed as bench, panel_grow
from .ink_phase_testbed import trial
from .bridge import Bridge

WEIGHTS = "f4a8747c12cf499ead3cb25ece58ee812b20f88eb102768046b8b601c720e0d9"
LOADER = "1cd9f14423c7694c10616a859266c8b8ef0f6d6b11463f137dc38acfeb095ebb"


def net(path):
    import torch
    import wsm_v3_model as wsm

    if hashlib.sha256(Path(wsm.__file__).read_bytes()).hexdigest() != LOADER:
        raise ValueError("Check the HoloLock revision and weights_only patch")
    with path.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != WEIGHTS:
            raise ValueError("Check WSM v3 checkpoint")
    torch.set_num_threads(2)
    torch.set_num_interop_threads(1)
    model, metadata = wsm.load_wsm_v3(path, device="cpu")
    if metadata["step"] != 29000 or metadata["ct_norm"] != "zscore_nonzero":
        raise ValueError("Check WSM version")
    return model.to(memory_format=torch.channels_last_3d)


def qb(model, ct):
    import torch
    from torch.nn import functional as F

    with torch.inference_mode():
        raw = torch.from_numpy(np.ascontiguousarray(ct, dtype=np.float32))[None, None]
        outputs = model(raw)
        q = F.avg_pool3d(outputs["Q"], 2)[0].numpy()
        band = F.avg_pool3d(outputs["band_p"], 2)[0, 0].numpy()
        return q, band


def starts(shape, side=128, stride=96):
    from itertools import product

    axes = []
    for n in shape:
        if n < side or n % 2 or side % 2:
            raise ValueError("Check half-voxel lattice")
        m = int(np.ceil((n - side) / stride))
        knots = 2 * np.rint(np.linspace(0, (n - side) / 2, m + 1)).astype(int)
        axes.append(knots)
    return list(product(*axes))


def native(obj, get):
    field = np.zeros(tuple(obj.size), "u1")
    for start, o in zip(obj.starts, obj.origins):
        field[tuple(slice(k, k + 256) for k in start)] = get(o)
    return field


def cubes(obj, get, folder, path, limit, side=128, stride=96):
    folder.mkdir(exist_ok=True, parents=True)
    ct = native(obj, get)
    model = None
    count = 0
    schedule = starts(obj.size, side, stride)
    for j, start in enumerate(schedule, 1):
        output = folder / ("_".join(map(str, start)) + ".npz")
        raw = np.ascontiguousarray(ct[tuple(slice(k, k + side) for k in start)])
        digest = hashlib.sha256(raw.tobytes()).hexdigest()
        if output.is_file():
            with np.load(output, allow_pickle=False) as data:
                if str(data["sha256"].item()) != digest:
                    raise ValueError("Check CT cache")
            continue
        if limit is not None and count >= limit:
            return False
        if model is None:
            model = net(path)
        t = time.monotonic()
        q, b = qb(model, raw)
        if not np.isfinite(q).all() or not np.isfinite(b).all():
            raise ValueError("Nonfinite field")
        tmp = output.with_suffix(".part")
        with tmp.open("wb") as f:
            np.savez(
                f,
                Q=q.astype("f2"),
                band=b.astype("f2"),
                origin=np.array(start) + obj.base,
                sha256=digest,
                duration=time.monotonic() - t,
            )
        tmp.replace(output)
        print(j, len(schedule), round(time.monotonic() - t, 2), flush=True)
        count += 1
    return True


def merged(folder, obj, side=128, stride=96):
    """Blend half-resolution Q and band from the native CT tiles."""
    h = side // 2
    shape = tuple(obj.size // 2)
    a = np.maximum(1.0 / 16.0, 1 - np.abs((np.arange(h, dtype="f4") + 0.5) * 2 / h - 1))
    w = a[None, None, :] * a[None, :, None] * a[:, None, None]
    q = np.zeros((5, *shape), "f4")
    band = np.zeros(shape, "f4")
    den = np.zeros(shape, "f4")
    digests = hashlib.sha256()
    n = 0
    for start in starts(obj.size, side, stride):
        path = folder / ("_".join(map(str, start)) + ".npz")
        with np.load(path, allow_pickle=False) as data:
            if not np.array_equal(data["origin"], obj.base + start):
                raise ValueError("Check Q and CT registration")
            region = tuple(slice(k // 2, k // 2 + h) for k in start)
            digests.update(bytes.fromhex(str(data["sha256"].item())))
            q[(slice(None), *region)] += data["Q"] * w
            band[region] += data["band"] * w
            den[region] += w
        n += 1
    if den.min() <= 0:
        raise ValueError("Incomplete panel")
    q /= den
    band /= den
    return (
        q,
        band,
        dict(
            inputs=digests.hexdigest(),
            tiles=n,
            q=hashlib.sha256(q).hexdigest(),
            band=hashlib.sha256(band).hexdigest(),
        ),
    )


def measures(obj, mesh, pitch, row, index, q, mark, voxel_um):
    known = row["known"]
    order = np.argsort(index)
    select = index[order]
    if len(select) != len(np.unique(select)):
        raise ValueError("One prediction per site")
    xyz = row["xyz"][known][select]
    normal = row["normal"][known][select]
    y = row["label"][known][select].astype(bool)
    use = np.zeros(known.shape, bool)
    use.flat[np.flatnonzero(known)[select]] = True
    if not np.allclose(q[order] + obj.base, xyz[:, ::-1], rtol=0, atol=0.0002):
        raise ValueError("Registration")
    far = np.linalg.norm(q[order] - mark, axis=1) >= 64
    global_grid = (mesh.astype(float) + obj.base).astype("f4")
    valid = np.isfinite(global_grid).all(-1)
    with Bridge(xyz, normal) as b:
        b.add(global_grid[..., ::-1], valid, pitch=pitch)
        bits = b.masks()
        accepted = b.accepted(unsigned=True)
        result = dict(
            n=len(q),
            ink=int(y.sum()),
            near=int(bits["near"].sum()),
            valid_normals=int(b.good.sum()),
            reached=int(accepted.sum()),
            positive=int((accepted & y).sum()),
            near_ambiguous=int((bits["near"] & (bits["ambiguous"] | bits["grazing"])).sum()),
            distant=int(far.sum()),
            distant_hits=int((accepted & far).sum()),
            count_guard12=int(b.accepted(guard=12.0, unsigned=True).sum()),
            emitted=b.grids[0],
            track=b.track(use, voxel_um, unsigned=True),
            track12=b.track(use, voxel_um, guard=12.0, unsigned=True),
        )
    d = panel_grow.distances(obj, mesh, pitch, q)[order]
    result.update(
        euclidean=int((d <= 4).sum()),
        euclidean_ink=int(((d <= 4) & y).sum()),
        farther_than_8=int((d > 8).sum()),
    )
    return result


def pretest(name, data, cache, fetch):
    obj, tensor, row, ix, owner, q, marks, get = data
    marks = marks[:1]
    src = bench.m7_reader(name, cache, fetch) if name in bench.ACQUISITIONS else None
    original = bench.starter(obj, tensor, marks)
    refined, meta = phase.refine(obj, original, marks, get, src)
    rad = int(np.ceil(np.linalg.norm(obj.size) / 8))
    ct = panel_grow.grow(panel_grow.CTField(obj, tensor), marks[0], rad, snap=0)
    a = {}
    for key, pitch, grid in [("slope", 2, original), ("phase", 2, refined), ("ct-grow", 4, ct)]:
        a[key] = measures(obj, grid, pitch, row, ix, q, marks[0], trial.PITCH[name])
    result = dict(panel=name, radius=rad, score=a)
    return result


def compare_q(name, data, folder):
    obj, tensor, row, ix, owner, q, marks, get = data
    Q, band, src = merged(folder, obj)
    rad = int(np.ceil(np.linalg.norm(obj.size) / 8))
    field = panel_grow.wsm_field(obj, Q, band)
    a = {}
    for snap in (0, 1):
        g = panel_grow.grow(field, marks[0], rad, snap=snap)
        a["wsmsnap" + str(snap)] = measures(obj, g, 4, row, ix, q, marks[0], trial.PITCH[name])
    return dict(panel=name, radius=rad, source=src, score=a)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("panel", choices=list(trial.PANEL))
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--weights", type=Path, help="WSM v3 EMA checkpoint")
    p.add_argument("--limit", type=int, help="Maximum number of additional WSM tiles in this run")
    p.add_argument("--task", choices=["controls", "predict", "score", "all"], default="all")
    a = p.parse_args()
    if a.task in ("all", "predict") and not a.weights:
        p.error("Supply --weights")
    if a.limit is not None and a.limit <= 0:
        p.error("Use a positive tile count")
    name = a.panel
    panel_grow.pinned_qsurf()
    data = bench.setup(name, a.cache, a.fetch)
    folder = a.out / (name + "-heads")
    a.out.mkdir(exist_ok=True, parents=True)

    def write(method, record):
        path = a.out / (name + "-" + method + ".json")
        if path.exists():
            if json.loads(path.read_bytes()) != record:
                raise ValueError("Choose new output for changed results")
        else:
            with path.open("x") as f:
                json.dump(record, f, allow_nan=False, indent=2)
        print(path, flush=True)

    if a.task in ("all", "controls"):
        write("pretest", pretest(name, data, a.cache, a.fetch))
    if a.task in ("all", "predict"):
        if not cubes(data[0], data[-1], folder, a.weights, a.limit):
            print("Batch finished. Repeat with the same arguments to complete the remaining tiles.")
            return
    if a.task in ("all", "score"):
        write("wsm", compare_q(name, data, folder))


if __name__ == "__main__":
    main()
