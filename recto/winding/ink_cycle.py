# SPDX-License-Identifier: MIT
"""Test whether a one-mark M7 fit switches layers under a small depth change."""
import numpy as np


def decide(delta, crests, graph):
    """Favor a competing branch only if repeated and substantially less variable.

    The variance is measured on the original supported grid. It penalizes
    large changes to the CT-derived shape without favoring a particular
    positive or negative displacement.
    """
    valid = np.isfinite(graph)
    zz = delta[:, valid]
    if zz.shape[0] != 5 or not zz.shape[1] or not np.isfinite(zz).all():
        raise ValueError("Check attempted fits and original support")
    crest = np.abs(np.asarray(crests) - crests[2]) <= 2
    distance = (np.abs(zz[:, None] - zz[None, :]) > 4).mean(axis=-1)
    votes = ((distance < 0.25) & crest[None, :]).sum(axis=1)
    sd = np.std(zz, axis=1)
    alternative = crest & (votes >= 2) & (distance[2] >= 0.25)
    preferred = alternative & (sd < sd[2] * np.sqrt(0.5))
    winner = int(np.argmin(np.where(preferred, sd, np.inf))) if preferred.any() else 2
    return winner, dict(
        offset=int(2 * winner - 4),
        split=bool(alternative.any()),
        votes=votes.tolist(),
        dispersion=sd.round(3).tolist(),
        fraction_changed=distance[2].round(5).tolist(),
        crests=list(map(int, crests)),
    )


def candidates(raw, graph, seed):
    """Move the phase analysis window, keep the same physical mark."""
    from .ink_phase import branch

    maps, metadata, crests = [], [], []
    for s in (-4, -2, 0, 2, 4):
        z = np.roll(raw, -s, axis=-1)
        if s > 0:
            z[..., -s:] = np.nan
        if s < 0:
            z[..., :-s] = np.nan
        dis, meta = branch(z, graph + s, seed)
        maps.append(s + dis)
        metadata.append(meta)
        crests.append(s + meta["crest"])
    stack = np.stack(maps)
    winner, record = decide(stack, crests, graph)
    return stack, winner, dict(**metadata[winner], stability=record)
