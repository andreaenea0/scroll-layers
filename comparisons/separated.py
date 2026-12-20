"""Generate native CT controls for bench.reserve without opening target meshes."""
import argparse
from pathlib import Path
import shutil
import tempfile

import batch
import numpy as np
from volume import Volume


class Stop(Exception):
    pass


class Reader(Volume):
    def __init__(self, scan, args):
        super().__init__(scan)
        self.args = args
        self.scan = scan

    def _load(self, key):
        p = self.root/key
        if not (p.exists() or p.is_symlink()):
            if not self.scan.fetch:
                raise FileNotFoundError(f"Uncached native CT block {p}")
            if (self.args.remaining == 0 or batch.CLOCK() > self.args.until
                    or shutil.disk_usage(self.root).free < self.args.reserve_gib*2**30):
                raise Stop()
            self.args.remaining -= 1
            self.scan._ensure(tuple(map(int, key.split("."))))
            self.fetched += 1
        return super()._load(key)


def fit(pipe, inference, read, prompt, args, index):
    scan = read(prompt["volume_url"], args.cache, fetch=args.fetch, workers=1)
    if scan.path.resolve() != scan.path or (scan.path/".zarray").is_symlink():
        raise ValueError("Expected an unaliased native acquisition")
    reader = Reader(scan, args)
    p, v = [np.asarray(prompt[k], np.float64) for k in ("seed", "advance")]
    steps = np.linalg.norm(np.diff(p, axis=0), axis=1)
    if np.any((steps < 35.) | (steps > 85.)):
        raise ValueError("Check seed spacing")
    try:
        arrays, times = batch.predict(pipe, inference, reader, p, v, index=index, time_refit=False)
    finally:
        reader.blocks.cache_clear()
    ct = dict(base=scan.base, shape_zyx=scan.shape, sha256_by_chunk=reader.chunk_sha256,
              sha256=batch.digest(reader.chunk_sha256))
    measurements = {r["method"]: r["process_s"] for r in times}
    return arrays, dict(prompt_sha256=batch.digest(prompt), ct=ct, cpu_seconds=measurements)


def produce(args):
    batch.snapshot.verify_sources()
    PublicScan, sources, _, _, _ = batch.project_modules()
    from bench import reserve
    sites = reserve.load(args.cache)
    prompts = sources.prompts(sites)
    folder = args.out/"records"
    folder.mkdir(exist_ok=True, parents=True)
    identity = dict(prompts=reserve.PROMPTS, sources=batch.snapshot.MANIFEST,
                    scripts={name: batch.snapshot.sha(batch.snapshot.ROOT/name)
                             for name in ("batch.py", "snapshot.py", "backend.py", "volume.py", "separated.py")},
                    weights={k: spec[1] for k, spec in batch.snapshot.MODELS.items()})
    path = args.out/"sources.json"
    if path.exists():
        if batch.read_json(path) != identity:
            raise ValueError("Different numerical inputs")
    else:
        with sources._output(path) as file:
            file.write(batch.encoded(identity)+b"\n")
    with tempfile.TemporaryDirectory(dir=args.out) as temp:
        models = None
        for index, key in enumerate(reserve.order(sites)):
            if index % args.step != args.first:
                continue
            if batch.CLOCK() > args.until:
                break
            dest = folder/key
            if dest.exists():
                existing = batch.read_json(dest/"inputs.json")
                if (existing["grid_sha256"] != batch.snapshot.sha(dest/"grid.npz")
                        or existing["prompt_sha256"] != batch.digest(prompts[key])):
                    raise ValueError("Damaged result or unexpected prompt")
                continue
            if models is None:
                models = batch.session(batch.snapshot.WEIGHTS, Path(temp))
            try:
                arrays, info = fit(*models, PublicScan, prompts[key], args, index)
            except Stop:
                break
            with tempfile.TemporaryDirectory(dir=folder) as root:
                output = Path(root)/"case"
                output.mkdir()
                p = output/"grid.npz"
                np.savez(p, **arrays, prompt_sha256=info["prompt_sha256"], ct=info["ct"]["sha256"])
                info["grid_sha256"] = batch.snapshot.sha(p)
                batch.write_json(output/"inputs.json", info)
                if dest.exists():
                    raise FileExistsError(dest)
                output.rename(dest)
            print(key, "predicted", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--seconds", type=int, default=740)
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--max-new", type=int, default=0, help="maximum additional native CT chunks")
    parser.add_argument("--reserve-gib", type=int, default=8)
    parser.add_argument("--first", type=int, default=0)
    parser.add_argument("--step", type=int, default=1)
    args = parser.parse_args()
    if (args.seconds <= 0 or not 0 <= args.first < args.step or args.reserve_gib <= 0 or
            bool(args.max_new) != args.fetch or args.max_new < 0):
        parser.error("Use positive limits and a zero-based lane. Fetch requires a positive block budget.")
    args.until = batch.CLOCK()+args.seconds
    args.remaining = args.max_new
    args.cache = args.cache.resolve(strict=True)
    produce(args)


if __name__ == "__main__":
    main()
