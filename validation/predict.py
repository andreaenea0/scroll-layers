"""Predict before evaluation. No access to reference files in this module."""

import json

import numpy as np
from scroll_layers.trace import trace
from scroll_layers.support import trace_observed
from scroll_layers.volume import PublicScan, window

from .common import HERE, PARIS, PINS, cached, digest, encode, read_prompts


class ParisScan:
    """Adapt the Blosc-compressed Scroll 1 array to scroll_layers.volume.window."""

    dtype = np.dtype("uint8")

    def __init__(self, path, fetch):
        self.path, self.fetch = path, fetch
        raw = cached(path / "metadata", PARIS + "/0/.zarray",
                     "a92c81a79db04256db5a1cb8f76e93888981c2c3900e95dc3128feee30a0eee0",
                     4096, fetch)
        self.shape = tuple(json.loads(raw)["shape"])
        self.hashes = json.loads((HERE / "paris-blocks.json").read_text())

    def block(self, key):
        from numcodecs import Blosc, blosc
        blosc.set_nthreads(1)
        name = "/".join(map(str, key))
        data = cached(self.path / name, PARIS + "/0/" + name, self.hashes[name],
                      128**3 + 1024, self.fetch)
        if int.from_bytes(data[4:8], "little") != 128**3:
            raise ValueError("Unexpected Blosc output size")
        out = np.empty((128,)*3, np.uint8)
        Blosc().decode(data, out=out)
        return out

    def __getitem__(self, slices):
        if any(s.start % 128 or s.stop-s.start > 128 for s in slices):
            raise IndexError("Expected one aligned block")
        block = self.block(tuple(s.start//128 for s in slices))
        return block[tuple(slice(0, s.stop-s.start) for s in slices)]

    def window(self, seed, advance):
        return window(self, seed, advance)


def verified_support(window):
    """Only for this unmasked scan. Every listed chunk was hash-checked."""
    out = np.zeros(window.image.shape, dtype=bool)
    for key in window.blocks:
        offset = 128*np.asarray(key)-window.origin[::-1]
        if np.any(offset < 0) or np.any(offset >= out.shape):
            raise ValueError("Block lies outside the CT crop")
        out[tuple(slice(int(i), int(i)+128) for i in offset)] = True
    return out


def predict(study, root, fetch):
    prompts = read_prompts(study, root)
    output = root / "predictions"
    if (output / "index.json").exists():
        raise FileExistsError("Use a fresh work directory for a new run")
    output.mkdir(parents=True, exist_ok=True)
    scans, records = {}, {}
    for key, prompt in prompts.items():
        url = prompt["volume_url"]
        if url not in scans:
            scans[url] = (ParisScan(root / "ct", fetch) if url == PARIS else
                          PublicScan(url, root / "ct", fetch=fetch, workers=1))
        seed, advance = prompt["seed"], prompt["advance"]
        image = scans[url].window(seed, advance)
        if not image.image.any():
            raise ValueError(f"Empty CT for {key}")
        if url == PARIS:
            result = trace_observed(image.image, verified_support(image), seed, advance,
                                    origin=image.origin, limit=17.5)
        else:
            result = trace(image.image, seed, advance, origin=image.origin, limit=17.5)
        dest = output / (key + ".npz")
        np.savez_compressed(dest, xyz=result.xyz, valid=result.valid)
        records[key] = digest(dest.read_bytes())
        del image
        print(key, flush=True)
    index = dict(study=study, prompt_sha256=PINS[study], predictions=records)
    (output / "index.json").write_bytes(encode(index))
