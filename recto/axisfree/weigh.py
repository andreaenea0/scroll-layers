"""Weigh the papyrus between two sheets, a check of the winding count that does not come from the surface network.

From one sheet to the next lies the papyrus of one winding, however wide the air between them is. If the network has
missed a sheet in between, it is twice as much. The weight of a step is the density of the scan above air along the
line between its ends, over the median of the steps 100 to 300 voxels away. The steps next to it do not count: they may
have missed the same sheet."""

import numpy as np
from scipy.ndimage import map_coordinates
from scipy.spatial import cKDTree

HEAVY = 1.49  # crown of PHerc. 139: 10% of the confirmed steps lie above it, and 93% of pairs of steps
SAMPLES, NEAR, FAR = 48, 100.0, 300.0  # points on a line, and voxels
CUBE, FEWEST = 48.0, 30  # voxels between places with a scale of their own, and steps needed for one


def density(points, tiles):
    """CT at every point, from the ct4 of the tiles. nan outside them."""
    value = np.full(len(points), np.nan, np.float32)
    for low, ct in tiles:
        at = (points - low - 1.5) / 4  # a voxel of ct4 is the mean of four
        here = np.flatnonzero(((at >= -0.5) & (at <= np.array(ct.shape) - 0.5)).all(1) & np.isnan(value))
        value[here] = map_coordinates(ct, at[here].T, np.float32, order=1, mode="nearest")
    return value


def air(tiles):
    """Density between the sheets: the darkest twentieth inside the scan."""
    count = sum(np.bincount(ct.ravel(), minlength=256) for _, ct in tiles)
    count[0] = 0  # outside the scan
    return int(np.searchsorted(np.cumsum(count), 0.05 * count.sum()))


def weigh(start, end, field):
    """Weight of the steps between two lists of points, in windings. nan where it cannot be told."""
    if missing := field.without_ct():
        raise ValueError(f"No ct4 in {', '.join(missing[:5])}, so steps there cannot be weighed")
    tiles = []
    for path, low, _ in field.tiles:
        with np.load(path) as f:
            tiles.append((low, f["ct4"]))
    along, dark = (np.arange(SAMPLES) + 0.5) / SAMPLES, air(tiles)
    weight = np.empty(len(start))
    for i in range(0, len(start), 50000):
        a, b = start[i : i + 50000], end[i : i + 50000]
        ct = density((a[:, None] + (b - a)[:, None] * along[:, None]).reshape(-1, 3), tiles).reshape(-1, SAMPLES)
        weight[i : i + 50000] = np.maximum(ct - dark, 0).mean(1) * np.linalg.norm(b - a, axis=1)
    known = np.flatnonzero(np.isfinite(weight))
    pick = np.random.default_rng(0).choice(known, min(150000, len(known)), replace=False)
    if not len(pick):
        return weight
    tree = cKDTree(start[pick])
    cube, of = np.unique(start // CUBE, axis=0, return_inverse=True)
    scale = np.full(len(cube), np.nan)
    centre = (cube + 0.5) * CUBE
    for i, c in enumerate(centre):
        ring = np.setdiff1d(tree.query_ball_point(c, FAR), tree.query_ball_point(c, NEAR), assume_unique=True)
        if len(ring) >= FEWEST:
            scale[i] = np.median(weight[pick[ring[:: len(ring) // 2000 + 1].astype(int)]])
    return weight / scale[of.ravel()]


def confirmed(point, outward, trust, field, trusted=0.95):
    """The trust, with none left in steps that hold more than one winding or cannot be weighed. Also how many those are.

    Only steps with at least the trust `trusted` are weighed. The others keep theirs."""
    k = np.flatnonzero((outward >= 0) & (trust >= trusted))
    heavy = k[~(weigh(point[k], point[outward[k]], field) <= HEAVY)]
    trust = trust.copy()
    trust[heavy] = 0
    return trust, len(heavy), len(k)
