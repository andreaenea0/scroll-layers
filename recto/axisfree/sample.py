"""A made-up roll to try the tool on, without a scan or a network: python -m recto.axisfree.sample FOLDER

Writes two tiles, one above the other, each a spiral of 16 windings, and the umbilicus."""

import argparse
import json
from pathlib import Path

import numpy as np


def roll(shape, pitch):
    """Distance of every voxel to a spiral around the middle of the block, recto side toward the centre."""
    _, y, x = np.meshgrid(*(np.arange(n, dtype=np.float32) for n in shape), indexing="ij", sparse=True)
    y, x = y - shape[1] / 2, x - shape[2] / 2
    phase = np.hypot(y, x) / pitch - np.arctan2(y, x) / (2 * np.pi)
    distance = (np.round(phase) - phase) * pitch
    radius = np.hypot(y, x)[0]
    distance[:, (radius < 2 * pitch) | (radius > shape[1] / 2 - 4)] = -5  # leave the corners out
    return np.broadcast_to(distance, shape)


def write(path, distance, origin):
    """One tile from the signed distance of every voxel to its closest recto face."""
    crest = (255 * np.exp(-((distance / 1.2) ** 2))).astype(np.uint8)
    recto = (np.clip(distance, -5, 5) * 25 + 128).astype(np.uint8)
    np.savez_compressed(path, origin_zyx=np.array(origin), crest=crest, s_recto=recto, scale=1.0)


def main():
    a = argparse.ArgumentParser(prog="python -m recto.axisfree.sample", description=__doc__.split("\n\n")[0])
    a.add_argument("folder", type=Path, help="new folder")
    folder = a.parse_args().folder
    folder.mkdir(parents=True)
    distance = roll((224, 544, 544), 15)
    centre = [{"z": z, "y": 500 + 272, "x": 700 + 272} for z in (1000, 1416)]
    for name, z in (("lower", 1000), ("upper", 1192)):
        write(folder / f"{name}.npz", distance, (z, 500, 700))
    (folder / "umbilicus.json").write_text(json.dumps({"control_points": centre}), encoding="utf-8")


if __name__ == "__main__":
    main()
