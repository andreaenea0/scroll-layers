# SPDX-License-Identifier: MIT
"""Same Ink Cube geometry and preprocessing with the original Reader V3 weights."""
import contextlib
import hashlib
import io
from pathlib import Path
import urllib.request

import torch

from . import ink_argus as core

URL = "https://huggingface.co/domenicor046/reader-v3/resolve/aee1d64bced4eb35546348f3d276b9e2a0b99c46/reader-v3.pth"
DIGEST = "ea405417450abd8ace1b8ff79ebce3adb646c5e48ab95da46844d77efe984d8a"


def reader(target, *, fetch=False, threads=2, fp32=False):
    target = Path(target)
    if target.is_file():
        data = target.read_bytes()
    elif fetch:
        with urllib.request.urlopen(URL, timeout=100) as response:
            data = response.read(138379660)
    else:
        raise FileNotFoundError(target)
    if hashlib.sha256(data).hexdigest() != DIGEST:
        raise ValueError("Check Reader V3 checkpoint")
    if not target.is_file():
        target.parent.mkdir(parents=True, exist_ok=True)
        with target.open("xb") as f:
            f.write(data)
    torch.set_num_threads(threads)
    if torch.get_num_interop_threads() != 1:
        torch.set_num_interop_threads(1)
    state = torch.load(io.BytesIO(data), map_location="cpu", weights_only=True)
    with contextlib.redirect_stdout(io.StringIO()):
        config = core.InkConfig.from_mapping({k: v for k, v in state["config"].items() if k != "loss"})
        net = core.make_model(config)
        net.load_state_dict(state["model"], strict=True)
        wrapped = core.TargetModel(
            net.eval(), input_pad_depth_to=getattr(config.model, "input_pad_depth_to", None)
        ).eval()

    return lambda x: core.apply(wrapped, x, fp32=fp32)
