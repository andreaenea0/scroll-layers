# SPDX-License-Identifier: MIT
"""Compare three complete local panels. No network, model or raw CT access."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np


REV = "e6c80d47f83d19d056ad8aad7da31a146c3afa03"
SOURCE = "https://github.com/HTC682/ink-in-3d/tree/" + REV
LICENSE = "https://creativecommons.org/licenses/by-nc/4.0/"
PANELS = {
    "PHerc0500P2": (
        "PHerc. 500P2",
        (384, 768),
        "1204ce512e7b69c50e3e8290f4019174f273664d59d127cbf81a38d3baf93f00",
    ),
    "PHerc0841": (
        "PHerc. 841",
        (320, 544),
        "c6f7b2f9b1d52bfb0a28129c1eb32c4c87ef5b7b89f3177227bfc5aa725dd64c",
    ),
    "PHerc0009B": (
        "PHerc. 9B",
        (256, 256),
        "b626087d659de8f162cf47c809442368a4dc1c87e389426027a14b334a84faf0",
    ),
}
KEYS = ("center_ap", "minus12_ap", "plus12_ap", "center_higher", "margin")
MASK = (162, 209, 225)
CREDIT = f"""Source data and derived panels under CC BY-NC 4.0  {LICENSE}
Giorgio Angelotti, Stephen Parsons, Sean Johnson, Elian Rafael Dal Prà, Johannes
Rudolph, Paul Tafforeau, Alessandro Mirone, Paul Henderson, Hendrik Schilling,
Forrest McDonald, David Josey, Youssef Nader, C. Seth Parker and W. Brent Seales.
Vesuvius Challenge – CT Scans of Herculaneum Papyri. https://scrollprize.org/data
HTC682, Ink in 3D. Extraction, registration, aggregation, masking, normals,
resampling, scores and evaluation. {SOURCE}
Changes by Scroll Layers. Added the axis-free Ink Cube result, recomputed
metrics and displayed the full masked grids as a common-scale comparison.
Ink in 3D contrast uses Domenico Russo's Reader V4. Ink Cube uses Argus v3 by
ruiconte. These panels include pseudo-labels. No endorsement is implied."""


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def average_precision(y, score):
    """Group ties before taking the precision at each recall increment."""
    _, groups, size = np.unique(-score, return_inverse=True, return_counts=True)
    positives = np.bincount(groups[y], minlength=len(size))
    precision = positives.cumsum() / size.cumsum()
    return float((precision * positives).sum() / positives.sum())


def metrics(labels, known, stack):
    if stack.shape != (3, *known.shape) or stack.dtype.kind != "f":
        raise ValueError("Expected three floating point planes, center then -12 then +12")
    y = labels[known]
    if not y.any() or y.all():
        raise ValueError("Both classes are required")
    v = stack[:, known]
    if not (np.isfinite(v).all() and v.min() >= 0.0 and v.max() <= 1.0):
        raise ValueError("Invalid prediction in the known mask")
    gap = v[0, y] - 0.5 * (v[1, y] + v[2, y])
    values = [average_precision(y, plane) for plane in v]
    return dict(zip(KEYS, [*values, float((gap > 0).mean()), float(gap.mean())]))


def inputs(name, panels, predictions, reference, allow_rerun=False):
    title, shape, pin = PANELS[name]
    archive = panels / (name + ".npz")
    saved = [root / (name + ".npy") for root in predictions if (root / (name + ".npy")).is_file()]
    if len(saved) != 1:
        raise ValueError(f"Expected exactly one saved prediction for {name}, found {len(saved)}")
    output = saved[0]
    if digest(archive) != pin:
        raise ValueError(f"{archive} does not match the pinned HTC682 release")
    with np.load(archive, allow_pickle=False) as row:
        label, known, contrast = row["label"], row["known"], row["contrast"]
    if label.shape != shape or known.shape != shape or known.dtype != bool:
        raise ValueError(f"Unexpected reference grid for {name}")
    if not np.isin(label[known], [0, 1]).all():
        raise ValueError("Expected binary reference values")
    label = label.astype(bool)
    axis_free = np.load(output, allow_pickle=False)
    info = dict(
        panel=name,
        title=title,
        shape=list(shape),
        cells=int(known.sum()),
        positive=int(label[known].sum()),
        panel_sha256=pin,
        axis_free_sha256=digest(output),
        rerun=False,
    )
    for method, stack in (("contrast", contrast), ("axis_free", axis_free)):
        expected = reference[name, method]
        if info["cells"] != int(expected["cells"]) or info["positive"] != int(expected["positive"]):
            raise ValueError(f"Mask or label count mismatch for {name}")
        values = metrics(label, known, stack)
        info[method] = values
        err = max(abs(values[k] - float(expected[k])) for k in KEYS)
        info[method + "_max_abs_diff"] = err
        if err > 5.0e-6:
            if method == "contrast" or not allow_rerun:
                raise ValueError(
                    f"{name} {method} differs from CSV by {err:.6g}. "
                    "Check panel identity, plane order and inference settings."
                )
            info["rerun"] = True
    return info, (label, contrast[0], axis_free[0]), known


def rgb(values, known):
    """Map all three arrays identically. Excluded cells have no gray value."""
    gray = 255 - np.rint(255.0 * values[known]).astype(np.uint8)
    pixels = np.full((*known.shape, 3), MASK, dtype=np.uint8)
    pixels[known] = gray[:, None]
    return pixels


def draw(info, planes, known, path, scale):
    from PIL import Image, ImageDraw, ImageFont, PngImagePlugin

    h, w = known.shape
    gap, pad, top = 18, 28, 124
    total = 3 * w + 2 * gap + 2 * pad
    bottom = top + h
    ink, sub, rule = "#172D36", "#475F69", "#BCCDD0"
    page = Image.new("RGB", (scale * total, scale * (bottom + 130)), "#F7F9F9")
    pen = ImageDraw.Draw(page)

    def line(x, y, string, size, bold=False, right=False):
        family = "DejaVuSans-Bold.ttf" if bold else "DejaVuSans.ttf"
        try:
            font = ImageFont.truetype(family, size * scale)
        except OSError:
            font = ImageFont.load_default(size=size * scale)
        pen.text(
            (x * scale, y * scale),
            string,
            fill=ink if bold else sub,
            font=font,
            anchor="rt" if right else "lt",
        )

    def rect(x0, y0, x1, y1, color):
        pen.rectangle((x0 * scale, y0 * scale, x1 * scale - 1, y1 * scale - 1), fill=color)

    def pixels(array, x, y):
        image = Image.fromarray(array)
        if scale != 1:
            image = image.resize(
                (scale * image.width, scale * image.height), Image.Resampling.NEAREST
            )
        page.paste(image, (x * scale, y * scale))

    old, new = info["contrast"]["center_ap"], info["axis_free"]["center_ap"]
    tag = "Local rerun" if info["rerun"] else "Reference surface"
    line(pad, 19, info["title"], 27, True)
    line(
        total - pad,
        27,
        f"{tag}    /    {h} rows by {w} columns    /    "
        f"{info['cells']:,} of {h*w:,} cells scored",
        14,
        right=True,
    )
    rect(pad, 59, total - pad, 60, rule)
    heads = ("Reference labels", "Ink in 3D contrast", "Ink Cube axis-free")
    notes = (
        f"{info['positive']:,} positive cells",
        f"Reader V4    AP {old:.5f}",
        f"Argus v3    AP {new:.5f}",
    )
    for i, plane in enumerate(planes):
        left = pad + i * (w + gap)
        line(left, 74, heads[i], 17, True)
        line(left, 99, notes[i], 14)
        rect(left - 1, top - 1, left + w + 1, bottom + 1, rule)
        pixels(rgb(plane, known), left, top)

    y = bottom + 21
    ramp = np.broadcast_to(np.linspace(0.0, 1.0, 145), (11, 145))
    rect(pad - 1, y - 1, pad + 146, y + 12, rule)
    pixels(rgb(ramp, np.ones_like(ramp, dtype=bool)), pad, y)
    for dx, text in ((0, "0"), (62, "0.5"), (137, "1")):
        line(pad + dx, y + 17, text, 12)
    rect(pad + 177, y, pad + 193, y + 16, MASK)
    line(pad + 201, y + 1, "Unscored", 14)
    line(
        total - pad,
        y + 1,
        f"Ink Cube minus contrast    {100*(new-old):+.2f} AP points",
        15,
        True,
        right=True,
    )
    line(
        pad,
        bottom + 64,
        "Darker means higher. Average precision (AP) uses all scored cells. "
        "Labels include pseudo-labels.",
        13,
    )
    rect(pad, bottom + 89, total - pad, bottom + 90, rule)
    line(
        pad,
        bottom + 102,
        "Angelotti et al. / Vesuvius Challenge    +    HTC682    +    Scroll Layers",
        12,
    )
    line(total - pad, bottom + 102, "CC BY-NC 4.0", 12, True, right=True)
    meta = PngImagePlugin.PngInfo()
    meta.add_itxt("Description", CREDIT)
    meta.add_itxt("License", LICENSE)
    meta.add_itxt("Measurements", json.dumps(info, allow_nan=False))
    page.save(path, pnginfo=meta)


def main():
    here = Path(__file__).resolve()
    csv_path = here.with_name("ink-panels.csv")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panels", type=Path, help="Local directory with pinned HTC682 archives")
    parser.add_argument("predictions", type=Path, help="Local ink_panels --output directory")
    parser.add_argument(
        "--reuse",
        type=Path,
        action="append",
        default=[],
        help="Additional output directory from --only. Repeat if needed.",
    )
    parser.add_argument("out", type=Path, nargs="?", help="New directory for all three boards")
    parser.add_argument("--csv", type=Path, default=csv_path)
    parser.add_argument(
        "--check-only", action="store_true", help="Compute and validate without rendering"
    )
    parser.add_argument(
        "--allow-rerun", action="store_true", help="Mark changed Ink Cube scores as a local rerun"
    )
    parser.add_argument("--scale", type=int, choices=(1, 2, 3), default=1)
    args = parser.parse_args()
    if not args.check_only and (args.out is None or args.out.exists()):
        parser.error("Choose a new directory or use --check-only")
    with args.csv.open(newline="", encoding="utf-8") as f:
        reference = {(row["panel"], row["method"]): row for row in csv.DictReader(f)}
    roots = [args.predictions, *args.reuse]
    data = [inputs(name, args.panels, roots, reference, args.allow_rerun) for name in PANELS]
    meta = dict(
        source=SOURCE,
        license=LICENSE,
        cell_scale=args.scale,
        reference_sha256=digest(args.csv),
        panels=[entry[0] for entry in data],
    )
    report = json.dumps(meta, indent=2, allow_nan=False)
    print(report)
    if args.check_only:
        return
    args.out.mkdir(parents=True, exist_ok=False)
    for info, planes, known in data:
        draw(info, planes, known, args.out / (info["panel"] + ".png"), args.scale)
    (args.out / "provenance.json").write_text(report + "\n", encoding="utf-8")
    (args.out / "CREDITS.txt").write_text(CREDIT + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
