"""Compute continuous coverage, regression counts and layer-distance controls."""
import numpy as np
from scipy import ndimage as ndi

from bench.span_score import _geometry, _measure
from scroll_layers._geometry import quadrilaterals


def _areas(faces):
    a, b, c, d = faces.transpose(1, 0, 2)
    return .5*(np.linalg.norm(np.cross(b-a, d-a), axis=1)+np.linalg.norm(np.cross(c-a, d-a), axis=1))


class Target:
    """One full, uncovered reference. Distances are measured to bilinear patches."""

    def __init__(self, truth, rows, um):
        self.rows = np.asarray(rows)
        self.um = um
        self.shape = truth.shape[:2]
        self.truth, self.normals, self.middle, bad, self.area = _geometry(
            [(0, truth, np.ones(self.shape, bool))], self.rows, um)
        self.weights = _areas(self.truth.faces)*um**2/1e8
        if bad or abs(self.weights.sum()-self.area) > 1e-5:
            raise ValueError("Invalid reference area")

    def coverage(self, p, ok, baseline=None):
        """Return serializable metrics and a mask for a paired comparison."""
        if ok.shape != self.shape:
            raise ValueError("Reference and prediction layouts differ")
        geo = _geometry([(0, p, ok)], self.rows, self.um)
        mesh, own, _, irregular, area = geo
        rev, orient = _measure(self.truth, mesh.tree.data, own)
        dist, cosine = _measure(mesh, self.truth.tree.data, self.normals)
        hit = (dist <= 4.) & (cosine >= .8)
        match = (rev <= 4.) & (orient >= .8)
        far = rev >= 8.
        faces = quadrilaterals(ok)
        labels, count = ndi.label(faces)
        # A strip of reference hits could have been supplied by two
        # disconnected proposals. Report both kinds of continuity.
        components, _ = ndi.label(hit.reshape(faces.shape))
        sizes = np.bincount(components.ravel(), weights=self.weights)
        bad = np.zeros_like(faces)
        bad[faces] = far
        distant, _ = ndi.label(bad)
        correct = np.zeros_like(faces)
        correct[faces] = match
        attached, _ = ndi.label(correct)
        proposed = np.bincount(attached[faces], weights=_areas(mesh.faces)*self.um**2/1e8)
        result = dict(hits=int(hit.sum()), matched=int(match.sum()), distant=int(far.sum()),
                      faces=int(len(rev)), target_faces=int(len(hit)), target_area_cm2=self.area,
                      area_cm2=area, matched_area_cm2=float(self.weights@hit),
                      largest_contiguous_cm2=float(sizes[1:].max(initial=0.)),
                      largest_matched_proposal_cm2=float(proposed[1:].max(initial=0.)),
                      largest_component=int(np.bincount(labels.ravel())[1:].max(initial=0)),
                      largest_distant=int(np.bincount(distant.ravel())[1:].max(initial=0)),
                      irregular=irregular, components=count, middle_hits=int(hit[self.middle].sum()),
                      middle_targets=int(self.middle.sum()))
        if baseline is not None:
            result.update(gained=int((hit & ~baseline).sum()), lost=int((baseline & ~hit).sum()))
        return result, hit
