"""Resumable native CT replay of a pinned PR 3024 selection.

By default no network access is allowed. Only an explicit --fetch-ct AND
--max-new N permit up to N anonymous GET attempts in this invocation,
including retries, across both workers. The local .zarray is mandatory.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from contextlib import contextmanager
import fcntl
import json
import hashlib
from multiprocessing import get_context
import os
from pathlib import Path
import shutil
import tempfile
import time
from urllib.error import HTTPError, URLError
from urllib.request import build_opener
from uuid import uuid4

import batch
import numpy as np
from volume import NoRedirect, RAW, Volume


class Pause(Exception):
    """Stop at a recoverable boundary. Completed records stay immutable."""


def remaining(deadline):
    seconds = deadline - batch.CLOCK()
    if seconds <= 0:
        raise Pause("time limit")
    return seconds


@contextmanager
def locked(path):
    with path.open("a+b") as f:
        fcntl.flock(f, fcntl.LOCK_EX)
        yield f


def publish(path, blob):
    """No replacement, including when a second worker won the race."""
    with tempfile.NamedTemporaryFile(dir=path.parent, prefix=".native-", delete=False) as tmp:
        temp = Path(tmp.name)
        try:
            tmp.write(blob)
            tmp.close()
            try:
                os.link(temp, path)
            except FileExistsError:
                if path.is_symlink() or path.stat().st_size != len(blob) or path.read_bytes() != blob:
                    raise ValueError(f"Concurrent cache entry differs at {path}")
        finally:
            tmp.close()
            temp.unlink(missing_ok=True)


class Fetch:
    """One budget file per invocation. Reservations precede every GET."""

    def __init__(self, invocation, worker, limit, reserve, deadline):
        self.counter = invocation / "attempts"
        self.worker = worker
        self.limit = limit
        self.reserve = reserve
        self.deadline = deadline
        self.opener = build_opener(NoRedirect()) if limit else None

    def request(self, base, key, root):
        if not self.limit:
            raise FileNotFoundError(f"Missing native CT {root/key}. Offline mode is active.")
        url = base + "/" + key.replace(".", "/")
        for retry in range(3):
            with locked(self.counter) as f:
                remaining(self.deadline)
                if f.seek(0, 2) >= self.limit:
                    raise Pause("request limit")
                # Leave room for another in-flight block from the second worker.
                if shutil.disk_usage(root).free < self.reserve + 2 * RAW:
                    raise Pause("free disk reserve")
                f.write(b"+")
            try:
                with self.opener.open(url, timeout=min(20, remaining(self.deadline))) as response:
                    if response.status != 200 or response.geturl() != url:
                        raise ValueError("Unexpected CT response or redirect")
                    data = response.read(RAW+1)
                    if len(data) != RAW:
                        raise ValueError(f"Wrong native CT length for {key}")
                    return data, 200
            except HTTPError as exc:
                exc.close()
                if exc.code == 404:
                    # PublicScan checked the level-0 fill value in .zarray.
                    return bytes(RAW), 404
                if exc.code not in (408, 429, 500, 502, 503, 504) or retry == 2:
                    raise
            except (TimeoutError, URLError, ConnectionError):
                if retry == 2:
                    raise
            time.sleep(min(2**retry, remaining(self.deadline)))


class Native(Volume):
    def __init__(self, scan, fetch):
        super().__init__(scan)
        self.budget = fetch
        self.status = {}

    def _load(self, key):
        p = self.root / key
        if not (p.exists() or p.is_symlink()):
            data, code = self.budget.request(self.url+"/0", key, self.root)
            publish(p, data)
            self.fetched += 1
            self.status[key] = code
            with (self.budget.worker/"downloads.jsonl").open("ab") as log:
                log.write(batch.encoded(dict(base=self.url, block=key, status=code,
                                             sha256=hashlib.sha256(data).hexdigest())) + b"\n")
        return super()._load(key)

    def read_region(self, origin, size):
        remaining(self.budget.deadline)
        return super().read_region(origin, size)


def scan_for(PublicScan, cache, prompt, metadata):
    scan = PublicScan(prompt["volume_url"], cache, fetch=False, workers=1)
    if (scan.fetch or tuple(metadata["shape_zyx"]) != scan.shape
            or metadata["level0_url"] != scan.base or scan.path.resolve() != scan.path
            or (scan.path/".zarray").is_symlink()):
        raise ValueError("Require a real acquisition directory and matching pinned CT metadata")
    return scan


def predict_one(pipe, inference, PublicScan, cache, task, fetch, records, time_refit):
    index, key, prompt, metadata = task
    p, v = [np.asarray(prompt[k], np.float64) for k in ("seed", "advance")]
    gaps = np.linalg.norm(np.diff(p, axis=0), axis=1)
    if np.any((gaps < 35.) | (gaps > 85.)):
        raise ValueError("Invalid 7-point spacing for upstream")
    start = batch.CLOCK()
    scan = scan_for(PublicScan, cache, prompt, metadata)
    reader = Native(scan, fetch)
    load = batch.CLOCK()-start
    try:
        arrays, runs = batch.predict(pipe, inference, reader, p, v, index=index, time_refit=time_refit)
    finally:
        reader.blocks.cache_clear()
    desc = dict(mode="native", base=scan.base, shape_zyx=scan.shape,
                metadata_sha256=batch.snapshot.sha(scan.path/".zarray"),
                sha256_by_chunk=reader.chunk_sha256, sha256=batch.digest(reader.chunk_sha256),
                downloaded=reader.status)
    info = dict(prompt_sha256=batch.digest(prompt), ct=desc, runs=runs, load_s=load,
                worker=str(fetch.worker.relative_to(records.parent)))
    # An interrupted worker cannot leave an apparently completed prediction.
    with tempfile.TemporaryDirectory(dir=records, prefix=".pending-") as tmp:
        path = Path(tmp) / "grid.npz"
        np.savez(path, **arrays, prompt_sha256=info["prompt_sha256"], ct=desc["sha256"])
        info["grid_sha256"] = batch.snapshot.sha(path)
        batch.write_json(Path(tmp)/"info.json", info)
        Path(tmp).rename(records/key)


def worker(job):
    args, invocation, slot, tasks = job
    PublicScan, *_ = batch.project_modules()
    folder = invocation / f"worker-{slot}"
    folder.mkdir()
    fetch = Fetch(invocation, folder, args.max_new, args.reserve_gib * 2**30, args.deadline)
    try:
        remaining(args.deadline)
        pipe, inference = batch.session(batch.snapshot.WEIGHTS, folder)
        for task in tasks:
            remaining(args.deadline)
            start = batch.CLOCK()
            predict_one(pipe, inference, PublicScan, args.cache, task, fetch,
                        args.out/"records", args.time_refit)
            print(f"worker {slot} {task[1]} done in {batch.CLOCK()-start:.1f}s", flush=True)
    except Pause as reason:
        return str(reason)
    return "done"


def all_ids(sites):
    """Include the short PHerc1218 stratum, interleaving hash-ranked groups."""
    groups = {}
    for key, site in sites.items():
        groups.setdefault(site["scroll"], {})[key] = site
    ranked = [batch.select_ids(s, per_scroll=len(s)) for _, s in sorted(groups.items())]
    return [s[i] for i in range(max(map(len, ranked))) for s in ranked if i < len(s)]


def read_record(folder, key, prompt):
    if folder.is_symlink() or not folder.is_dir():
        raise ValueError(f"Invalid record at {key}")
    info = batch.read_json(folder/"info.json")
    ct = info["ct"]
    if (info["prompt_sha256"] != batch.digest(prompt) or ct["mode"] != "native"
            or ct["base"] != prompt["volume_url"]+"/0"
            or ct["sha256"] != batch.digest(ct["sha256_by_chunk"])
            or info["grid_sha256"] != batch.snapshot.sha(folder/"grid.npz")):
        raise ValueError(f"Broken record for {key}")
    return info


def score(args, sites, prompts, records, sources, Reference, evaluate):
    scores, rows, timings, chunks = {}, [], [], {}
    for key, info in records.items():
        remaining(args.deadline)
        ct = info["ct"]
        for block, checksum in ct["sha256_by_chunk"].items():
            if chunks.setdefault((ct["base"], block), checksum) != checksum:
                raise ValueError(f"CT changed between native reads of {block}")
        folder = args.out / "records" / key
        path = folder / "score.json"
        if path.exists():
            row = batch.read_json(path)
            if (row["grid_sha256"] != info["grid_sha256"]
                    or row["sha256"] != batch.digest(row["scores"])):
                raise ValueError(f"Score checksum mismatch at {key}")
            scores[key] = row["scores"]
        else:
            result = batch.score_one(folder/"grid.npz", info, prompts[key], sites[key],
                                     args.cache, key, sources, Reference)
            payload = dict(grid_sha256=info["grid_sha256"], scores=result, sha256=batch.digest(result))
            publish(path, batch.encoded(payload)+b"\n")
            scores[key] = result
        label = dict(id=key, scroll=sites[key]["scroll"])
        rows.extend(dict(**label, method=m, **scores[key][m]) for m in batch.METHODS)
        timings.extend(dict(**label, worker=info["worker"], **rec) for rec in info["runs"])
    report = evaluate(sites, scores)
    with tempfile.TemporaryDirectory(dir=args.out, prefix=".report-") as tmp:
        folder = Path(tmp)
        batch.write_json(folder/"measurements.json", records)
        batch.write_json(folder/"aggregate.json", report)
        batch.write_json(folder/"scores.json", scores)
        batch.write_csv(folder/"scores.csv", rows)
        batch.write_csv(folder/"timings.csv", timings)
        delta = (batch.published_deltas(args.scores, scores, sites, evaluate, folder)
                 if args.scores else None)
        summary = dict(n=len(sites), ct="native", distinct_blocks=len(chunks),
                       max_abs_coverage_delta_vs_published=delta, summary=report["summary"],
                       outputs_sha256={f.name: batch.snapshot.sha(f) for f in folder.iterdir()})
        batch.write_json(folder/"run.json", summary)
        folder.rename(args.out/"report")
    print(json.dumps(summary, allow_nan=False, indent=2), flush=True)


def run(args):
    batch.snapshot.verify_sources()
    PublicScan, sources, Reference, evaluate, hashes = batch.project_modules()
    doc = batch.read_json(args.cache/"starts.json", batch.OFFICIAL)
    if doc["atlas_commit"] != sources.ATLAS_REVISION:
        raise ValueError("Unexpected benchmark revision")
    sites = doc["starts"]
    start_hash = batch.OFFICIAL
    if args.external:
        from bench import extra
        sites = batch.read_json(args.cache/"external.json")
        extra.validate(sites)
        doc["scans"] = extra.acquisitions(sites, args.cache)
        start_hash = batch.snapshot.sha(args.cache/"external.json")
        hashes["bench/extra.py"] = batch.snapshot.sha(batch.snapshot.PROJECT/"bench"/"extra.py")
    if args.plan:
        plan = batch.read_json(batch.snapshot.PROJECT/"evidence"/"plan.json")["secondary"]["visual_replay"]
        ids = plan["named_examples_from_baseline"] + plan["ordered_per_scroll_sample"]
        ids = batch.select_ids(sites, explicit=list(dict.fromkeys(ids)))
    elif args.all or args.external:
        ids = all_ids(sites)
    else:
        ids = batch.select_ids(sites, explicit=batch.read_json(args.ids) if args.ids else None,
                               per_scroll=args.per_scroll)
    sites = {k: sites[k] for k in ids}
    prompts = sources.prompts(sites)
    args.scores = (args.cache/"scores1.json" if not args.external and
                   (args.cache/"scores1.json").is_file() else None)
    files = ("native.py", "batch.py", "snapshot.py", "volume.py", "backend.py")
    fixed = dict(ids=ids, starts_sha256=start_hash, prompts_sha256=batch.digest(prompts),
                 scores_sha256=batch.PUBLISHED if args.scores else None, ct="native",
                 thresholds=dict(villa=.50, permissive=.10, accepted=.92), steps=12,
                 source_manifest=batch.snapshot.MANIFEST, project_sha256=hashes,
                 scripts_sha256={k: batch.snapshot.sha(batch.snapshot.ROOT/k) for k in files},
                 time_refit=args.time_refit)
    manifest = args.out/"manifest.json"
    if manifest.exists():
        if batch.read_json(manifest) != fixed:
            raise ValueError("Different selection, code or protocol. Use a separate --out.")
    else:
        if any(f.name != ".lock" for f in args.out.iterdir()):
            raise ValueError("Unrecognised output folder")
        publish(manifest, batch.encoded(fixed)+b"\n")
    root = args.out/"records"
    root.mkdir(exist_ok=True)
    tasks = []
    scans = {}
    for index, key in enumerate(ids):
        prompt = prompts[key]
        scroll = sites[key]["scroll"]
        metadata = doc["scans"][scroll]
        if scroll not in scans:
            scans[scroll] = scan_for(PublicScan, args.cache, prompt, metadata)
        if (root/key).exists():
            read_record(root/key, key, prompt)
        else:
            tasks.append((index, key, prompt, metadata))
    if (args.out/"report").exists():
        summary = batch.read_json(args.out/"report"/"run.json")
        if tasks or any(batch.snapshot.sha(args.out/"report"/name) != h
                        for name, h in summary["outputs_sha256"].items()):
            raise ValueError("Incomplete or corrupt report")
        print(f"Already complete: {len(ids)} prompts", flush=True)
        return True
    invocation = args.out/"sessions"/uuid4().hex
    invocation.mkdir(parents=True)
    config = dict(fetch_ct=args.fetch_ct, max_new=args.max_new, seconds=args.seconds,
                  jobs=args.jobs, reserve_gib=args.reserve_gib, pending=len(tasks))
    batch.write_json(invocation/"settings.json", config)
    reasons = []
    if tasks:
        jobs = [(args, invocation, i, tasks[i::args.jobs]) for i in range(min(len(tasks), args.jobs))]
        if len(jobs) == 1:
            reasons = [worker(jobs[0])]
        else:
            with ProcessPoolExecutor(max_workers=2, mp_context=get_context("spawn")) as pool:
                reasons = list(pool.map(worker, jobs))
    count = sum((root/k).is_dir() for k in ids)
    complete = False
    if count == len(ids):
        records = {k: read_record(root/k, k, prompts[k]) for k in ids}
        try:
            score(args, sites, prompts, records, sources, Reference, evaluate)
            complete = True
        except Pause as reason:
            reasons.append(f"scoring: {reason}")
    counter = invocation/"attempts"
    status = dict(complete=complete, predicted=count, selected=len(ids), workers=reasons,
                  requests=counter.stat().st_size if counter.exists() else 0,
                  elapsed_s=args.seconds+batch.CLOCK()-args.deadline)
    batch.write_json(invocation/"status.json", status)
    print(json.dumps(status), flush=True)
    return complete


def main(argv=None):
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("cache", "out"):
        cli.add_argument("--"+name, type=Path, required=True)
    group = cli.add_mutually_exclusive_group(required=True)
    group.add_argument("--plan", action="store_true", help="24 example starts from evidence/plan.json")
    group.add_argument("--ids", type=Path, help="JSON array of public start IDs")
    group.add_argument("--per-scroll", type=int)
    group.add_argument("--all", action="store_true", help="All 439 starts, interleaved by scroll")
    group.add_argument("--external", action="store_true", help="216 extra ATLAS starts from bench.extra")
    cli.add_argument("--time-refit", action="store_true")
    cli.add_argument("--jobs", type=int, default=1, choices=(1, 2))
    cli.add_argument("--seconds", type=int, default=780, help="Soft wall clock budget per invocation")
    cli.add_argument("--fetch-ct", action="store_true", help="Opt in to public native CT GET requests")
    cli.add_argument("--max-new", type=int, default=0, help="GET limit including retries, both workers combined")
    cli.add_argument("--reserve-gib", type=int, default=8, help="Free disk space to preserve when fetching")
    args = cli.parse_args(argv)
    if (args.max_new < 0 or bool(args.max_new) != args.fetch_ct
            or args.seconds <= 0 or args.reserve_gib < 1):
        cli.error("Use --fetch-ct with positive --max-new. Seconds and disk reserve must be positive.")
    args.deadline = batch.CLOCK() + args.seconds
    args.cache = args.cache.resolve(strict=True)
    args.out.mkdir(parents=True, exist_ok=True)
    with (args.out/".lock").open("a+b") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        return run(args)


if __name__ == "__main__":
    raise SystemExit(0 if main() else 75)
