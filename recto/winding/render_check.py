# SPDX-License-Identifier: MIT
"""Fixed PHerc. 211 check of historical surface volumes. Input data stay local.

CPU inference implements the published scrollprize/ink_9um seed 42 architecture
from the parameter names. See render-compat.md for exact inputs and settings.
"""
import argparse
from pathlib import Path
import hashlib, json, tempfile, shutil, subprocess
import numpy as np
import tifffile
from .render_compat import Source, write

MODEL = "e635558ae6a1a807a7e5ec1e83adfd45bc3c0ac53883ea43f1d4e085d62a9cab"
XS = [x for x in range(384, 5505, 256) if x not in (3456, 3712)]


def reader(weights):
    """Make a CPU-only evaluation function for the named public checkpoint."""
    import torch
    import torch.nn.functional as F

    torch.set_num_threads(1)
    with weights.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != MODEL:
            raise ValueError("Check seed 42 step 75000")
        f.seek(0)
        model = torch.load(f, map_location="cpu", weights_only=True)
    if list(model["config"]["patch_size"]) != [17, 128, 128]:
        raise ValueError("Check patch size")
    w = model["model"]

    def layer(x, key, stride=1, active=True):
        k = w[key + ".conv.weight"]
        x = F.conv2d(x, k, w.get(key + ".conv.bias"), stride=stride, padding=k.size(-1) // 2)
        x = F.instance_norm(x, weight=w[key + ".norm.weight"], bias=w[key + ".norm.bias"])
        return F.leaky_relu(x, 0.01) if active else x

    @torch.inference_mode()
    def infer(tile):
        v = np.ascontiguousarray(tile, dtype="f").reshape(-1)
        low, center, high = np.percentile(v, [1, 50, 99]).astype("f")
        mad = np.median(np.abs(v - center))
        v = (v.clip(low, high) - center) / np.maximum(mad * np.float32(1.4826), np.float32(1.0))
        x = (
            torch.from_numpy(v)
            .reshape(1, 1, 17, 128, 128)
            .contiguous(memory_format=torch.channels_last_3d)
        )
        for i in [0, 3]:
            h = "depth_fusion.features."
            x = F.conv3d(x, w[h + str(i) + ".weight"], padding=1)
            k = h + str(i + 1)
            x = F.instance_norm(x, weight=w[k + ".weight"], bias=w[k + ".bias"])
            x = F.leaky_relu(x, 0.01).contiguous(memory_format=torch.channels_last_3d)
        key = "depth_fusion.attention_logits"
        gate = F.conv3d(x, w[key + ".weight"], w[key + ".bias"]).softmax(2)
        x = torch.cat([(gate * x).sum(2), x.amax(2)], 1)
        enc = "network.shared_encoder."
        x = layer(x, enc + "stem.convs.0")
        pyramid = []
        for i, repeat in enumerate((1, 3, 4, 6, 6, 6)):
            for j in range(repeat):
                b = f"{enc}stages.{i}.blocks.{j}"
                stride = 2 if i and not j else 1
                skip = F.avg_pool2d(x, 2) if stride == 2 else x
                if b + ".skip.1.conv.weight" in w:
                    skip = layer(skip, b + ".skip.1", active=False)
                x = layer(x, b + ".conv1", stride)
                x = F.leaky_relu(layer(x, b + ".conv2", active=False) + skip, 0.01)
            pyramid.append(x)
        dec = "network.shared_decoder."
        for i, skip in enumerate(pyramid[-2::-1]):
            k = f"{dec}transpconvs.{i}"
            up = F.conv_transpose2d(x, w[k + ".weight"], w[k + ".bias"], stride=2)
            x = layer(torch.cat((up, skip), dim=1), f"{dec}stages.{i}.convs.0")
        key = "network.task_heads.ink"
        return F.conv2d(x, w[key + ".weight"], w[key + ".bias"]).sigmoid()[0, 0].numpy()

    return infer


def predict(net, volume):
    if volume.dtype != np.uint8 or volume.shape != (28, 256, 256):
        raise ValueError("Unexpected stack")
    total = np.zeros((256, 256), "f")
    mass = np.zeros_like(total)
    h = np.hanning(128)
    weight = np.maximum(np.outer(h, h), 1.0e-4).astype("f")
    for i in (0, 64, 128):
        for j in (0, 64, 128):
            s = np.s_[i : i + 128, j : j + 128]
            total[s] += net(volume[6:23, i : i + 128, j : j + 128]) * weight
            mass[s] += weight
    if not np.isfinite(total).all():
        raise ValueError("Non-finite probability")
    return total / mass


def reference(folder, x):
    if (folder / "0/.zarray").is_file():
        folder = folder / "0"
    header = json.loads((folder / ".zarray").read_bytes())
    if (
        header["shape"] != [28, 1720, 6000]
        or header["chunks"] != [28, 128, 128]
        or header["dtype"] != "|u1"
        or header["compressor"]
        or header["filters"]
        or header["order"] != "C"
    ):
        raise ValueError("Check reference Zarr level")
    sep = header.get("dimension_separator", ".")
    if sep not in (".", "/"):
        raise ValueError("Unexpected key format")

    def tile(i, j):
        return np.fromfile(folder / sep.join(("0", str(i), str(j))), "u1").reshape(28, 128, 128)

    j = x // 128
    return np.block([[tile(i, j), tile(i, j + 1)] for i in (9, 10)])


def binary(app, volume, segment, target, x, linear):
    args = [
        str(app.resolve()),
        "vc_render_tifxyz",
        "--volume",
        str(volume),
        "--segmentation",
        str(segment),
        "--scale",
        "1",
        "-g",
        "0",
        "--num-slices",
        "28",
        "--slice-step",
        "1",
        "--flip-normals",
        "--crop-x",
        str(x),
        "--crop-y",
        "1152",
        "--crop-width",
        "256",
        "--crop-height",
        "256",
        "--cache-gb",
        "1",
        "--tif-output",
        str(target),
    ]
    if linear:
        args.extend(["--surface-interpolation", "linear"])
    subprocess.run(args, check=True, timeout=600)
    return np.stack([tifffile.imread(f) for f in sorted(target.glob("*.tif"), key=lambda f: int(f.stem))])


def difference(a, b):
    e = np.abs(a.astype(np.int16) - b)
    axes = (1, 2)
    per = np.stack([np.count_nonzero(e == 0, axis=axes), e.sum(axes, dtype=np.int64), e.max(axes)], 1)
    return dict(
        n=int(e.size),
        exact=int((e == 0).sum()),
        error=int(e.sum()),
        maximum=int(e.max()),
        per_plane=per.tolist(),
    )


def change(a, b):
    d = np.abs(a.astype(float) - b) * 255.0
    return dict(
        n=int(d.size),
        error=float(d.sum()),
        maximum=float(np.max(d)),
        r=float(np.corrcoef(a.ravel(), b.ravel())[0, 1]),
    )


def record(x, images, hashes, net):
    def compare(evaluate, values):
        out = {k: evaluate(v, values["reference"]) for k, v in values.items() if k != "reference"}
        out["vs_old"] = evaluate(values["compat"], values["old"])
        return out

    ct = compare(difference, images)
    ink = compare(change, {k: predict(net, v) for k, v in images.items()})
    return dict(
        x=x,
        ct_sha256={k: hashlib.sha256(v.tobytes()).hexdigest() for k, v in images.items()},
        blocks=hashlib.sha256(json.dumps(hashes, sort_keys=True).encode()).hexdigest(),
        ct=ct,
        ink=ink,
    )


def run(a):
    net = reader(a.weights)
    src = Source(a.volume)
    a.output.mkdir(parents=True, exist_ok=False)
    for x in [128] if a.pilot else XS:
        with tempfile.TemporaryDirectory(dir=a.output) as tmp:
            d = Path(tmp).resolve()
            mesh = d / "211.tifxyz"
            mesh.mkdir()
            for k in ("x.tif", "y.tif", "z.tif", "meta.json"):
                shutil.copyfile(a.segment / k, mesh / k)
            imgs = {"reference": reference(a.reference, x)}
            for key, app in [("old", a.old), ("new", a.current), ("linear", a.current)]:
                imgs[key] = binary(app, a.volume.resolve(), mesh, d / key, x, key == "linear")
            src.hashes.clear()
            write(src, mesh, d / "sample.npy", [x, 1152, 256, 256], 28, True)
            imgs["compat"] = np.load(d / "sample.npy", allow_pickle=False)
            row = record(x, imgs, src.hashes, net)
            (a.output / f"deltas-{x}.json").write_text(json.dumps(row, allow_nan=False) + "\n")


def summary(folder):
    rows = [json.loads((folder / f"deltas-{x}.json").read_bytes()) for x in XS]
    if [r["x"] for r in rows] != XS:
        raise ValueError("Check crop indices")
    out = {}
    for key in ["old", "new", "linear", "compat", "vs_old"]:
        ct = [r["ct"][key] for r in rows]
        ink = [r["ink"][key] for r in rows]
        n = sum(c["n"] for c in ct)
        exact = sum(c["exact"] for c in ct)
        total = sum(c["error"] for c in ct)
        planes = np.array([c["per_plane"] for c in ct])
        if n != 34865152 or not np.array_equal(planes[:, :, :2].sum((0, 1)), [exact, total]):
            raise ValueError("Inconsistent totals")
        out[key] = dict(
            ct_match=exact,
            ct_total=n,
            rate=exact / n,
            mae=total / n,
            maximum=max(c["maximum"] for c in ct),
            minimum=min(c["exact"] / c["n"] for c in ct),
            worst_plane=float(planes[:, :, 0].sum(0).min() / (len(XS) * 65536)),
            ink_mae=sum(c["error"] for c in ink) / sum(c["n"] for c in ink),
            ink_maximum=max(c["maximum"] for c in ink),
            min_r=min(c["r"] for c in ink),
        )
        if key in ("new", "linear", "old"):
            out[key]["lower_errors_compat"] = sum(
                r["ink"]["compat"]["error"] < r["ink"][key]["error"] for r in rows
            )
    out["pass"] = all(
        r["ct"]["compat"]["exact"] > max(r["ct"][k]["exact"] for k in ("new", "linear"))
        and r["ct"]["compat"]["exact"] >= 0.99 * 28 * 256**2
        for r in rows
    )
    return dict(held_out_x=XS, summary=out, rows=rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("old", "current", "volume", "segment", "reference", "weights", "output"):
        p.add_argument(k, type=Path)
    p.add_argument("--pilot", action="store_true")
    args = p.parse_args()
    run(args)
    if not args.pilot:
        print(json.dumps(summary(args.output)["summary"], indent=2))
