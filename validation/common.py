"""Small, bounded public downloads and checks on the frozen prompt manifests."""

import hashlib
import json
from pathlib import Path
import time
from urllib.error import HTTPError, URLError
from urllib.request import build_opener, HTTPRedirectHandler, Request


HERE = Path(__file__).resolve().parent
BASE = "https://dl.ash2txt.org/full-scrolls/Scroll1/PHercParis4.volpkg/"
PARIS = BASE + "volumes_zarr_standardized/54keV_7.91um_Scroll1A.zarr"
S3 = "https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/"
PINS = {
    "native": "c369ddc41be559548e876115fdbf19e657f474106685c6209eaeeeaf2782c43a",
    "paris": "7a80b065011132e758305ceca388b5a4d28da4c02d12ad48b030a057c3b89b60",
}


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def encode(doc):
    return (json.dumps(doc, indent=2, allow_nan=False)+"\n").encode()


def read_prompts(study, root):
    raw = (root / "prompts.json").read_bytes()
    if digest(raw) != PINS[study]:
        raise ValueError(f"{study} prompt file differs from the frozen plan")
    doc = json.loads(raw)
    if any(set(p) != {"seed", "advance", "volume_url"} for p in doc.values()):
        raise ValueError("Unexpected prompt fields")
    return doc


class _NoRedirect(HTTPRedirectHandler):
    def redirect_request(self, *args, **kwargs):
        raise ValueError("Unexpected redirect")


def cached(path, url, expected, limit, fetch, *, byte_range=False):
    """No implicit network. Bounded GETs only from the two fixed data sources."""
    if not url.startswith((BASE, S3)):
        raise ValueError("Unexpected data source")
    exists = path.is_file()
    if exists:
        if path.stat().st_size > limit:
            raise ValueError(f"Oversized cache entry {path.name}")
        raw = path.read_bytes()
    else:
        if not fetch:
            raise FileNotFoundError(f"{path} missing. Pass --fetch to allow public downloads.")
        headers = {"Range": f"bytes=0-{limit-1}"} if byte_range else {}
        for attempt in range(4):
            try:
                request = Request(url, headers=headers)
                with build_opener(_NoRedirect).open(request, timeout=30) as reply:
                    if reply.status != (206 if byte_range else 200):
                        raise ValueError(f"Unexpected HTTP response for {path.name}")
                    raw = reply.read(limit+1)
                    break
            except HTTPError as exc:
                if attempt == 3 or exc.code not in (408, 429, 500, 502, 503, 504):
                    raise
            except (URLError, TimeoutError, ConnectionError):
                if attempt == 3:
                    raise
            time.sleep(2**attempt)
    if not raw or len(raw) > limit or digest(raw) != expected:
        raise ValueError(f"Source digest or size mismatch for {path.name}")
    if not exists:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(raw)
    return raw
