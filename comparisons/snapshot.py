"""Verify comparison inputs offline. Fetch only explicitly requested files."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import shutil
import sys
import tempfile
from urllib.parse import unquote, urlparse
import urllib.request


ROOT = Path(__file__).resolve().parent
PROJECT = ROOT.parent
CACHE = ROOT/".cache"
SOURCES = CACHE/"villa"
SCORING = CACHE/"scoring"
WEIGHTS = CACHE/"weights"
GIT = "d4f8ee852f85f1561df8d042e98b4c55fb60b316"
REV = "36262f70820155b196e5c2cd3468923011e34201"
VILLA = "443497f0f584f6b3e414b4379c6ad4ed1d7faacc"
MANIFEST = "244a6d1c2235346a01969b33f221973fbac05e6783648081f2888ec2385d290b"
REQ = "70b330b5a36859d72bc8557a30c41b137c585e9ff2de7d0f984e375e07293b73"
HF = f"https://huggingface.co/CanadaApollo6/sheet-tracer-ct-accept/resolve/{REV}/"
RAW = f"https://raw.githubusercontent.com/CanadaApollo6/villa/{GIT}/"
BASE = f"https://huggingface.co/scrollprize/sheet_tracer_7pt_gap60/resolve/{VILLA}/"
SCORERS = {
    "front_seed.py": (3507, "eea29de598870a1bef4047b75cc82ef81e141440cdbddb0133b754552fa7d3db"),
    "front_metric.py": (3970, "684290c6a4113998033359019b358b87df98ef4858520821194deb6d52729d28"),
}
MODELS = {
    "last.pt": (296682544, "b1d133bcb8bf3595fb9f3676baca82ad64acae3010a55a65b1dda25b2cc853ec"),
    "local.safetensors": (6631356, "d39f15b3b1992a2eefb26f9c63570841f74c16805ee7b77622560ae8139f0852"),
    "profile.safetensors": (2115428, "da9c529dbebabacfbf03b7094469cfafa4ab5389a1b42317ccefaac012a5d125"),
    "trust1.safetensors": (492360, "39c14d555d4c5b7cb1b60bb39aa1c9a6de3d72e0b9822808e547726bbcf303e0"),
    "trust2.safetensors": (492360, "6c281a1d3edd90e4bfef45e233f61acb70f8b43f731cbb92a6f6c776883b89cb"),
    "trust3.safetensors": (858760, "43124b1df6ba4e8dbcc39ee9c1d79ecb7a592ee5eaa55a274767042bd50c17db"),
}


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def check(path, expected):
    if path.is_symlink() or not path.is_file() or sha(path) != expected:
        raise ValueError(f"Missing file or SHA-256 mismatch at {path}")


class RestrictedRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        dest = urlparse(newurl)
        host = dest.hostname or ""
        if (urlparse(req.full_url).hostname == "raw.githubusercontent.com"
                or dest.scheme != "https" or dest.username or dest.password
                or dest.port not in (443, None)
                or not (host == "huggingface.co" or host.endswith((".hf.co", ".huggingface.co")))):
            raise ValueError("Unexpected source redirect")
        return super().redirect_request(req, fp, code, msg, headers, newurl)


def prepare_file(path, url, size, expected, *, fetch, local_sha=None):
    """Stream exact byte counts to a temporary file. Publish by linking, never replace."""
    if path.resolve() != path:
        raise ValueError(f"Refusing a symlink at {path}")
    if fetch and not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        if shutil.disk_usage(path.parent).free < size + 8 * 2**20:
            raise OSError("Insufficient space to fetch comparison input")
        opener = urllib.request.build_opener(RestrictedRedirect())
        with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as out:
            tmp = Path(out.name)
            try:
                remaining = size
                with opener.open(url, timeout=90) as response:
                    if response.status != 200:
                        raise OSError(f"Unexpected HTTP status for {path.name}")
                    while data := response.read(min(2**20, remaining+1)):
                        remaining -= len(data)
                        if remaining < 0:
                            raise ValueError(f"Oversized download for {path.name}")
                        out.write(data)
                out.close()
                if remaining:
                    raise ValueError(f"Truncated download for {path.name}")
                check(tmp, expected)
                if local_sha:
                    # Only the checkpoint loader changes. No fallback to arbitrary pickle.
                    tmp.write_bytes(tmp.read_bytes().replace(b"weights_only=False", b"weights_only=True"))
                    check(tmp, local_sha)
                os.link(tmp, path)
            finally:
                out.close()
                tmp.unlink(missing_ok=True)
    check(path, local_sha or expected)


def verify_sources(fetch=False):
    check(ROOT/"villa-files.json", MANIFEST)
    check(ROOT/"requirements-linux-cpu.txt", REQ)
    files = json.loads((ROOT/"villa-files.json").read_bytes())

    def obtain(key):
        spec = files[key]
        path = SOURCES/key
        patch = key.endswith("/sheets/checkpoint.py")
        prepare_file(path, RAW+key, spec["size"], spec.get("download_sha256", spec["sha256"]),
                     fetch=fetch, local_sha=spec["sha256"] if patch else None)
        data = path.read_bytes()
        if patch:
            data = data.replace(b"weights_only=True", b"weights_only=False")
        if hashlib.sha1(f"blob {len(data)}\0".encode()+data).hexdigest() != spec["git"]:
            raise ValueError(f"Wrong upstream Git object at {key}")

    if fetch:
        with ThreadPoolExecutor(4) as pool:
            list(pool.map(obtain, files))
    else:
        for key in files:
            obtain(key)
    extra = {str(f.relative_to(SOURCES)) for f in SOURCES.rglob("*")
             if f.is_symlink() or (f.is_file() and "__pycache__" not in f.parts)} - files.keys()
    if extra:
        raise ValueError(f"Unexpected files in the Villa source directory: {sorted(extra)}")
    for name, (size, checksum) in SCORERS.items():
        prepare_file(SCORING/name, HF+"eval/scoring/"+name, size, checksum, fetch=fetch)
    return len(files)


def verify_models(directory=WEIGHTS, fetch=False):
    for name, (size, checksum) in MODELS.items():
        url = (BASE if name == "last.pt" else HF)+name
        prepare_file(directory/name, url, size, checksum, fetch=fetch)
    return {name: spec[1] for name, spec in MODELS.items()}


def environment():
    if (sys.implementation.name != "cpython" or sys.version_info[:2] != (3, 14)
            or platform.system() != "Linux" or platform.machine() != "x86_64"):
        raise RuntimeError("Use CPython 3.14 on Linux x86_64")
    result = {}
    check(ROOT/"requirements-linux-cpu.txt", REQ)
    for line in (ROOT/"requirements-linux-cpu.txt").read_text().splitlines():
        if line.startswith("#") or not line:
            continue
        name, _, url, _ = line.split()
        version = unquote(url.rsplit("/", 1)[-1]).split("-")[1]
        actual = importlib.metadata.version(name)
        if actual != version:
            raise ValueError(f"Expected {name}=={version}, found {actual}")
        result[name] = version
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--fetch-sources", action="store_true", help="Download missing pinned code")
    cli.add_argument("--fetch-weights", action="store_true", help="Download missing pinned models")
    cli.add_argument("--check-weights", action="store_true", help="Verify model files")
    cli.add_argument("--environment", action="store_true", help="Verify the CPU environment")
    args = cli.parse_args()
    print(f"Verified {verify_sources(args.fetch_sources)} Villa files, CPU lock and two scoring modules")
    if args.environment:
        print(environment())
    if args.check_weights or args.fetch_weights:
        print(verify_models(fetch=args.fetch_weights))
