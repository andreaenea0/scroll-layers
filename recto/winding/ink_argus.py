"""Run one checksummed, frozen Argus model on intensities from a crop."""

import hashlib
import urllib.request as U
from pathlib import Path

import numpy as np
import torch
from scipy.special import expit
from vesuvius.ink_detection.config import InkConfig
from vesuvius.ink_detection.inference.inference_runtime import TargetModel
from vesuvius.ink_detection.models.model import make_model


def argus_checkpoint(target, *, fetch=False):
    url = "https://huggingface.co/ruiconte/argus-v3/resolve/dc8eaad65adda3722a8c57d93fb5cb98811e845b/argus-v3.pth"
    target = Path(target)
    if target.is_file():
        data = target.read_bytes()
    elif fetch:
        with U.urlopen(url, timeout=80) as r:
            data = r.read(272902858)
    else:
        raise FileNotFoundError(f"{target} (pass --fetch-weights to download the pinned version)")
    if (
        hashlib.sha256(data).hexdigest()
        != "2d887d2bffaadcefae1507bea269e04e1e79c47a6320cce6071d701b4089bbe3"
    ):
        raise ValueError("Check original weights")
    if not target.is_file():
        target.parent.mkdir(parents=True, exist_ok=True)
        with target.open("xb") as file:
            file.write(data)
    return target


def argus(target, fetch):
    f = torch.load(argus_checkpoint(target, fetch=fetch), map_location="cpu", weights_only=True)
    config = InkConfig.from_mapping({k: v for k, v in f["config"].items() if k != "loss"})
    net = make_model(config)
    net.load_state_dict(f["model"], strict=True)
    return TargetModel(
        net.eval(), input_pad_depth_to=getattr(config.model, "input_pad_depth_to", None)
    ).eval()


def model(target, *, fetch=False, threads=2):
    torch.set_num_threads(threads)
    if torch.get_num_interop_threads() != 1:
        torch.set_num_interop_threads(1)
    import contextlib
    import io

    with contextlib.redirect_stdout(io.StringIO()):
        return argus(target, fetch)


def apply(net, x, *, fp32=False):
    # x: H,W,17
    x = x.astype(np.float32)
    use = (x > 0).all(2)
    if not use.any():
        return np.zeros(use.shape, "f4")
    a = x[use]
    lo, hi = np.percentile(a, [0.5, 99.9])
    med = np.median(a)
    scale = 1.4826 * np.median(np.abs(a - med))
    z = (np.clip(x, lo, hi) - med) / max(scale, 1)
    z[~use] = 0.0
    z = np.ascontiguousarray(z.transpose((2, 0, 1))[None, None], dtype="f4")
    with torch.inference_mode(), torch.autocast(device_type="cpu", dtype=torch.bfloat16, enabled=not fp32):
        ans = net(torch.from_numpy(z))
        return expit(ans[0, 0].float().numpy())


def reader(target, *, fetch=False, threads=2, fp32=False):
    net = model(target, fetch=fetch, threads=threads)
    return lambda x: apply(net, x, fp32=fp32)
