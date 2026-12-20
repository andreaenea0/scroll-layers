"""Rank small surface regions for inspection without a reference mesh."""

import math
import uuid

import numpy as np

from ._geometry import dot, normal, quadrilaterals


def priority(grid, prior, forward, backward, risk):
    """Raise inspection priority where paths, local strain or normals disagree.

    Inputs include the tentative fits on both sides of any rejected face.
    Evaluate before masking. The index has no probabilistic interpretation.
    """
    separation = np.linalg.norm(forward-backward, axis=-1)
    closest = np.minimum(np.linalg.norm(grid-forward, axis=-1),
                         np.linalg.norm(grid-backward, axis=-1))
    bend = np.abs(1.-dot(normal(prior, .65), normal(grid, .65)))
    drift = np.linalg.norm(prior-grid, axis=-1)
    steps = np.linalg.norm(np.diff(grid, axis=0), axis=-1)
    strain = np.pad(np.abs(steps-20.), ((1, 0), (0, 0)), mode="edge")
    return (risk+.14*np.minimum(separation, 40.)+.3*np.minimum(closest, 20.)+
            6.*bend+.35*strain+.08*np.minimum(drift, 40.))


def rank(xyz, valid, risk, *, side=3):
    """Partition quadrilaterals into tiles and return one existing point per tile.

    Average the score over the footprint, including any gaps in the tile.
    Choose the valid corner nearest its center. Omit empty tiles altogether.
    Coordinates and vertex indices refer to the proposed TIFXYZ.
    """
    if not isinstance(side, int) or side < 1:
        raise ValueError("Expected a positive tile side in faces")
    if (valid.ndim != 2 or valid.dtype != np.bool_ or xyz.shape != valid.shape+(3,)
            or risk.shape != valid.shape or not np.isfinite(risk).all()
            or not np.isfinite(xyz[valid]).all() or (xyz[valid] < 0.).any()):
        raise ValueError("Expected a finite surface and matching scores")
    use = quadrilaterals(valid)
    h, w = use.shape
    scores = .25*(risk[:-1, :-1]+risk[1:, :-1]+risk[:-1, 1:]+risk[1:, 1:])
    queue = []
    for i in range(0, h, side):
        for j in range(0, w, side):
            u, v = min(h, i+side), min(w, j+side)
            block = use[i:u, j:v]
            if not block.any():
                continue
            corners = np.zeros((u-i+1, v-j+1), bool)
            for a, b in np.ndindex(2, 2):
                corners[a:a+u-i, b:b+v-j] |= block
            r, c = np.nonzero(corners)
            idx = np.argmin((2*r-(u-i))**2+(2*c-(v-j))**2)
            y, x = i+int(r[idx]), j+int(c[idx])
            queue.append(dict(rows=[i, u], cols=[j, v], faces=int(block.sum()),
                              risk=float(scores[i:u, j:v].mean()), row=y, col=x,
                              xyz=xyz[y, x].astype("<f4").tolist()))
    return sorted(queue, key=lambda a: -a["risk"])


def markers(queue, percent=20):
    """A fresh VC3D v1 collection for the first fraction of the review queue."""
    if not isinstance(percent, int) or not 1 <= percent <= 100:
        raise ValueError("Review percentage must be an integer between 1 and 100")
    count = math.ceil(len(queue)*percent/100)
    if not count:
        raise ValueError("No complete faces to review")
    points = {}
    for i, site in enumerate(queue[:count], 1):
        points[str(i)] = dict(p=site["xyz"], creation_time=0, wind_a=None)
    group = dict(uuid=str(uuid.uuid4()), name="Inspect these surface tiles",
                 color=[1., .48, .07], points=points, metadata={"winding_is_absolute": False})
    return {"vc_pointcollections_json_version": "1", "collections": {"1": group}}
