"""Fuse trajectories, then trace back to check their physical consistency."""
import numpy as np
from scipy import ndimage as ndi
from scipy.spatial import cKDTree

from ._front import FRONTS, march
from ._geometry import dot, export_field, normal, spatial
from ._offset import BALANCED, FITS, correct, relax


def projection(query, target, n):
    """Point to nearest local plane, with an explicit penalty for lost overlap."""
    _, idx = cKDTree(target.reshape(-1, 3)).query(query.reshape(-1, 3))
    hit = target.reshape(-1, 3)[idx].reshape(query.shape)
    m = normal(target, 1.3).reshape(-1, 3)[idx].reshape(query.shape)
    delta = hit-query
    displacement = dot(delta, m)
    transverse = np.sqrt(np.maximum(0., dot(delta, delta)-displacement**2))
    distance = np.maximum(np.abs(displacement), np.maximum(transverse-4., 0.))
    return distance, displacement, dot(m, n)


def _merge(paths):
    """A four-voxel kernel prevents a distant candidate pulling on the mean."""
    first = paths[0]
    n = normal(first, 1.3)
    comparisons = np.stack([np.stack(projection(first, v, n)) for v in paths[1:]])
    distance, offset, cosine = comparisons.transpose(1, 0, 2, 3)
    weights = np.exp(-.5*(distance/4.)**2)*np.maximum(0., cosine)**2
    shift = (weights*offset).sum(0)/(1.+weights.sum(0))
    fused = first+shift[..., None]*n
    fused[0, ::15] = first[0, ::15]
    return fused, distance.clip(0., 18.), cosine


def _forward_score(direct, paths, distance, cosine):
    """Combine large-scale agreement with local and upstream disagreement."""
    n = normal(paths[0], 1.3)
    uncorrected = np.stack([projection(paths[0], v, n)[0] for v in direct[1:]])
    uncorrected = uncorrected.clip(0., 18.)

    def reduce(x):
        return export_field(spatial(x, 1.5))

    # Paths 1..3 provide other chord estimates, 4..5 use structure tensors.
    chord = reduce(np.log1p(distance[:3]).mean(0))
    tensor = reduce(np.log1p(distance[3:]).mean(0))
    angle = reduce(np.arccos(cosine[3:].clip(-1., 1.)).mean(0))
    raw = reduce(np.log1p(uncorrected).mean(0))
    broad = ndi.gaussian_filter(
        1.6*tensor + angle/.1 + chord + 1.5*raw, (3., 6.), mode="nearest",
    )
    local = ndi.gaussian_filter(
        reduce(uncorrected[:3].mean(0)), (1.85, 3.), mode="nearest",
    )
    maximum = reduce(distance[:3].max(0)).clip(0., 8.)
    upstream = ndi.gaussian_filter(maximum, (.7, 2.1), mode="nearest")
    return broad+local+.6*np.maximum.accumulate(upstream, axis=0)


def _reverse_score(volume, fused, depth, front):
    """Restart from just seven distant samples and trace back past the rim."""
    seed = fused[depth, ::15].copy()
    advance = fused[depth-2, ::15]-seed
    back = march(volume, seed, advance, front, steps=depth+4)
    back = correct(volume, back, BALANCED, radius=23)
    gap, _, _ = projection(fused, back, normal(fused, 1.3))
    evidence = spatial(np.log1p(gap), 1.6)
    # This return path has no measurements beyond its own start.
    evidence[depth:] = evidence[depth-1]
    measured = ndi.gaussian_filter(export_field(evidence), (.7, 1.3), mode="nearest")
    return measured.cumsum(axis=0)/np.arange(1, len(measured)+1)[:, None]


def solve(volume, seed, advance):
    """Return a dense 4-voxel grid and a 13 x 37 disagreement field."""
    direct = [march(volume, seed, advance, front) for front in FRONTS]
    paths = [correct(volume, x, f) for x, f in zip(direct, FITS)]
    fused, distances, cosines = _merge(paths)
    outward = _forward_score(direct, paths, distances, cosines)
    far = _reverse_score(volume, fused, 56, FRONTS[3])
    near = _reverse_score(volume, fused, 36, FRONTS[0])
    score = outward + 2.*(far+near)
    corrected = relax(volume, fused)
    return relax(volume, corrected), score
