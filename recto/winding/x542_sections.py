"""Plot measured paired CT samples from the optional X542 native check."""

import argparse
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont


def plot(source, dest):
    with np.load(source) as d:
        first = d["april"]
        second = d["january"]
        x = d["radial_offsets"]
    if first.shape != second.shape or first.shape[1] != len(x):
        raise ValueError("Check section arrays")
    if dest.exists() or dest.is_symlink():
        raise FileExistsError(dest)
    w = 1100
    left = 78
    height = len(x)
    out = Image.new("RGB", (left + w + 18, 2 * height + 200), "#111a22")
    dr = ImageDraw.Draw(out)

    def write(x, y, s, size=16, color="#e7eef4", anchor="lt"):
        try:
            font = ImageFont.truetype("DejaVuSans.ttf", size)
        except OSError:
            font = ImageFont.load_default(size=size)
        dr.text((x, y), s, font=font, fill=color, anchor=anchor)

    write(18, 16, "PHerc. 139    /    X542       One wall across two CT acquisitions", 23)
    write(left, 55, "Separated meshes", 15, "#75d9da")
    write(left + w, 55, "Lower split at X542", 15, "#75d9da", "rt")
    for n, (name, a) in enumerate(
        [("April 2026     1.129 µm", first), ("January 2026     2.399 µm", second)]
    ):
        top = 104 + n * (height + 47)
        write(left, top - 23, name, 16)
        # One display window for both scans, without per-image contrast fitting.
        v = np.uint8(np.clip((a[:, ::-1].T.astype(float) - 20) * 255.0 / 160.0, 0, 255))
        out.paste(Image.fromarray(v).resize((w, height), Image.Resampling.BOX), (left, top))
        for value in (100, 50, 0, -50):
            y = top + int(abs(x[::-1] - value).argmin())
            label = f"{value:+d}" if value else "0"
            color = "#ffca78" if value == 0 else "#bfd1e0"
            write(left - 12, y, label, 14, color, "rm")
            dr.line((left - 9, y, left - 1, y), fill=color, width=2)
            dr.line((left + w, y, left + w + 9, y), fill=color, width=2)
    write(
        18,
        2 * height + 164,
        "Vertical scale in µm from the estimated wall. Horizontal position follows the sampled path. Same gray window, 20 to 180.",
        15,
        "#bfd1e0",
    )
    out.save(dest, optimize=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sections", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    plot(args.sections, args.output)
