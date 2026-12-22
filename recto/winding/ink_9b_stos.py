# SPDX-License-Identifier: MIT
"""Same PHerc. 9B sites using the Vesuvius Challenge STOS teacher."""

import argparse
import hashlib
import importlib.util
from itertools import product
import json
from pathlib import Path
import sys
import time
import urllib.request

import numpy as np
import torch

from . import ink_9b as sites

MODEL_SHA = "d9c1266311f870cc3655f632b2aad81e49d253b60cba4fe96f7d57662268bf37"
CHECKPOINT_SHA = "6f6e11ce85b8f0fa744e4d1630354747669bd83b2e9136248b095184558f94ba"
FILE = "stos-25.57m-linear-fs4.pt"
URL = (
    "https://huggingface.co/scrollprize/stos/resolve/"
    "38deedbfaee18939b94ecaac7fc7d9d2bd493e6a/" + FILE
)


def reader(path, checkpoint, fetch=False):
    if hashlib.sha256(path.read_bytes()).hexdigest() != MODEL_SHA:
        raise ValueError("Check Villa model.py version")
    if not checkpoint.is_file() and fetch:
        with urllib.request.urlopen(URL, timeout=100) as response:
            data = response.read(102396685)
        if hashlib.sha256(data).hexdigest() != CHECKPOINT_SHA:
            raise ValueError("Check STOS checkpoint")
        checkpoint.parent.mkdir(exist_ok=True, parents=True)
        with checkpoint.open("xb") as h:
            h.write(data)
    if hashlib.sha256(checkpoint.read_bytes()).hexdigest() != CHECKPOINT_SHA:
        raise ValueError("Check STOS checkpoint")
    spec = importlib.util.spec_from_file_location("reference_stos", path)
    api = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = api
    spec.loader.exec_module(api)
    weights = torch.load(checkpoint, map_location="cpu", weights_only=True)
    net = api.stos(api.config_from_settings(weights["settings"]))
    state = {k.removeprefix("_orig_mod."): v for k, v in weights["teacher"].items()}
    net.load_state_dict(state, strict=True)
    return api, net.eval()


@torch.inference_mode()
def run(raw, model, q, side):
    """Match the native uint8 input, stride-4 linear head and aligned 8x8 masks."""
    api, net = model
    if side not in (128, 256) or raw.shape != (256, 256, 256) or raw.dtype != np.uint8:
        raise ValueError("Check cube")
    if not np.all((q >= 64) & (q < 192)):
        raise ValueError("Check coordinates")
    # Index i on the returned feature cube samples input 4*i in each axis.
    # A 128-wide raw crop thus covers 125 native positions per dimension.
    # For a 128-wide target ROI Villa adds an end-flush start three voxels later.
    offsets = (64, 67) if side == 128 else (0,)
    raw_tensor = torch.from_numpy(raw)
    valid = raw_tensor.reshape(256, 32, 8, 32, 8).amax(dim=(2, 4)) > 0
    valid = valid.repeat_interleave(8, dim=1).repeat_interleave(8, dim=2)
    num = np.zeros(len(q), "f4")
    den = np.zeros(len(q), "f4")
    count = 0
    start = time.perf_counter()
    for origin in product(offsets, repeat=3):
        points = q - origin
        z = np.where(np.all((points >= 0) & (points <= side - 4), axis=1))[0]
        if not len(z):
            continue
        sp = tuple(slice(k, k + side) for k in origin)
        volume = raw_tensor[sp].contiguous()
        mask = valid[sp].contiguous()
        if not mask.any():
            continue
        ct = torch.where(mask, volume.float() / 255, 0.0)
        field = net(ct[None], mask[None])[0].float()
        count += 1
        zyx = torch.as_tensor(points[z], dtype=torch.float32)
        feat = api.sample_field(field, zyx, net.config.field_stride)
        logit = api.ink_logits(net.ink, feat).numpy().reshape(-1)
        dist = (zyx - (side - 1) * 0.5) / (side * 0.125)
        weight = torch.exp(-0.5 * dist.square()).prod(1).numpy()
        weight *= valid[tuple(q[z].T)].numpy()
        den[z] += weight
        num[z] += logit * weight
    scores = np.zeros(len(q), "f4")
    good = den > 0
    value = np.clip(num[good] / den[good], -40, 40)
    scores[good] = 1.0 / (1.0 + np.exp(-value))
    return dict(scores=scores, calls=count, reader_seconds=time.perf_counter() - start,
                masked=int((~good).sum()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--model", type=Path, help="Local pinned Villa model.py")
    parser.add_argument("--side", type=int, choices=(128, 256), required=True)
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--limit", type=int)
    parser.add_argument("--score", action="store_true")
    args = parser.parse_args()
    if args.threads < 1 or (args.limit is not None and args.limit < 0):
        parser.error("Choose positive threads and a nonnegative limit")
    folder = args.out / f"stos-{args.side}"
    d = sites.data(args.cache, args.fetch)
    if args.score:
        scores, gaps, work = sites.collect(d, folder)
        result = dict(metrics=sites.assess(d, scores, gaps), work=work)
        print(json.dumps(result, allow_nan=False))
        return
    if not args.model:
        parser.error("Supply --model for inference")
    torch.set_num_threads(args.threads)
    torch.set_num_interop_threads(1)
    model = reader(args.model, args.cache / FILE, args.fetch)
    ct = sites.panels.scan(args.cache, sites.NAME, args.fetch)

    def evaluate(raw, model, q):
        return run(raw, model, q, args.side)

    sites.predict(ct, d, model, folder, count=args.limit, solver=evaluate)


if __name__ == "__main__":
    main()
