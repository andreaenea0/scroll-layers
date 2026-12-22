"""From tiles on disk to sheets."""

import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from . import trust
from .graph import patches
from .native import library
from .solve import join, solve_slab

SLAB, MARGIN = 192, 16


def one_slab(job):
    field, z0, z1, level = job
    volumes = field.read(z0 - MARGIN, z1 + MARGIN)
    if volumes is None:
        return None
    crest, recto, origin = volumes
    np.greater_equal(crest, level * 255, out=crest, casting="unsafe")
    p, pairs = patches(crest, recto, origin, MARGIN)
    del volumes, crest, recto  # a full cross-section of a scroll fills the memory of a laptop
    return solve_slab(p, pairs) if len(p) else None


def solve(field, level=0.4, workers=1):
    """Slabs of 192 slices, solved one by one."""
    library()
    starts = range(field.low[0], field.high[0], SLAB)
    jobs = [(field, z, min(z + SLAB, field.high[0]), level) for z in starts]
    if workers > 1:
        fresh = {"max_tasks_per_child": 1} if sys.version_info >= (3, 11) else {}  # returns the memory
        with ProcessPoolExecutor(workers, **fresh) as pool:
            slabs = list(pool.map(one_slab, jobs))
    else:
        slabs = [one_slab(j) for j in jobs]
    slabs = [s for s in slabs if s is not None]
    if not slabs:
        raise SystemExit("No sheet in the field at this level")
    return slabs


def run(field, level=0.4, workers=1):
    """Sheets over all tiles."""
    return join(solve(field, level, workers))


def run_with_trust(field, level=0.4, workers=1):
    """Sheets, and for every patch its piece (-1 = leave out) and confidence."""
    slabs = solve(field, level, workers)
    loose = trust.links(slabs)
    sheets = join(slabs)
    return sheets, *trust.certify(sheets, loose, trust.crest(sheets.patches, field))
