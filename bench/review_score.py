"""Audit the ranked tile queue after reconstruction on a complete reference."""

import numpy as np

from .metric import _Surface, _faces, _normal
from scroll_layers._geometry import quadrilaterals
from scroll_layers.review import rank


def review_score(arr, truth):
    """Count distant and unmatched predicted faces at fixed inspection budgets."""
    indices = np.indices((len(truth)-1, truth.shape[1]-1)).reshape(2, -1)
    reference = _Surface(_faces(truth.astype(float), *indices))
    valid = quadrilaterals(arr["valid"])
    r, c = np.nonzero(valid)
    pred = _faces(arr["solution"].astype(float), r, c)
    bad = np.zeros_like(valid)
    far = np.zeros_like(valid)
    if len(pred):
        distance, cosine = reference.measure(pred.mean(1), _normal(pred, .5, .5))
        far[r, c] = distance >= 8.
        bad[r, c] = (distance > 4.) | (cosine < .8)
    queue = rank(arr["solution"], arr["valid"], arr["risk"])
    report = dict(tiles=len(queue), faces=int(valid.sum()),
                  distant=int(far.sum()), miss=int(bad.sum()))
    matched = []
    for site in queue:
        rows, cols = site["rows"], site["cols"]
        area = np.s_[rows[0]:rows[1], cols[0]:cols[1]]
        if valid[area].sum() != site["faces"]:
            raise ValueError("Invalid tile geometry")
        matched.append([site["faces"], far[area].sum(), bad[area].sum()])
    a = np.asarray(matched, dtype=int).reshape(-1, 3)
    if a.sum(0).tolist() != [report[k] for k in ("faces", "distant", "miss")]:
        raise ValueError("Incomplete tile coverage")
    for pct in (10, 20, 50):
        cut = (len(queue)*pct+99)//100
        out = a[:cut].sum(0).tolist()
        report[str(pct)] = dict(tiles=cut, faces=out[0], distant=out[1], miss=out[2],
                                expected_distant=report["distant"]*cut/max(len(queue), 1))
    return report
