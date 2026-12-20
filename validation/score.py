"""Measure saved lattices. Keep every failure in the forward denominator."""

from collections import Counter
import json
import math

import numpy as np
from bench.metric import Reference

from .common import HERE, PINS, digest, encode, read_prompts
from .sources import ORIGIN, prompt_bytes, reconstruct


TAGS = ("target", "other", "background", "outside", "short", "missing")
METHODS = ("straight", "trace", "pitch20", "pitch20_same_support")


def straight(seed, advance):
    """A transparent reference-free extrapolation, using seven points only."""
    def expand(a):
        return np.stack([np.interp(np.arange(19)/3, np.arange(7), y) for y in np.array(a).T], -1)
    v = expand(advance)
    return expand(seed) + np.arange(13)[:, None, None] * 20 * v / np.linalg.norm(v, axis=1)[:, None]


def read_predictions(study, root):
    """Check all submitted predictions before reconstructing any reference."""
    prompts = read_prompts(study, root)
    folder = root / "predictions"
    index = json.loads((folder / "index.json").read_bytes())
    if (index["study"] != study or index["prompt_sha256"] != PINS[study]
            or index["predictions"].keys() != prompts.keys()):
        raise ValueError("Incomplete run or mismatched prompt manifest")
    predictions = {}
    for key, prompt in prompts.items():
        file = folder / (key + ".npz")
        if digest(file.read_bytes()) != index["predictions"][key]:
            raise ValueError(f"{key}: prediction archive digest mismatch")
        with np.load(file, allow_pickle=False) as arrays:
            xyz, ok = arrays["xyz"], arrays["valid"]
        if (ok.shape != (13, 37) or ok.dtype != bool or xyz.shape != (*ok.shape, 3)
                or not np.isfinite(xyz[ok]).all() or not ok[0].all()
                or not np.array_equal(xyz[0, ::6], prompt["seed"])):
            raise ValueError(f"{key}: invalid lattice or starter")
        predictions[key] = dict(xyz=xyz, valid=ok,
                                straight_xyz=straight(prompt["seed"], prompt["advance"]),
                                straight_valid=np.ones((13, 19), bool))
    return predictions


def stations(xyz, valid):
    """Sample the middle of the common edge, or the centre of one coarse quad."""
    stride = (xyz.shape[1]-1)//18
    start = np.arange(2, 16)*stride
    if stride == 2:
        mid = xyz[:, start+1]
    else:
        mid = (xyz[:, start] + xyz[:, start+1])*.5
    use = np.logical_and.reduce([valid[:, start+j] for j in range(stride+1)])
    return (mid[1:]+mid[:-1])*.5, use[1:] & use[:-1]


def score_slots(seg, site, xyz, ok, *, support=None):
    """Measure all 84 native instance slots. Row/column indices start at zero.

    Lateral index j samples the 20-voxel interval [40+20j, 60+20j].
    On 37 columns, the midpoint lies exactly on a shared edge. stations()
    requires all six vertices spanning the adjacent pair of quads.
    """
    center, use = stations(xyz, ok)
    if support is not None:
        use &= support
    direction = np.sign(site["advance"][0][2])
    if not direction:
        raise ValueError("A signed Z prompt is required")
    labels, categories = [], []
    for r in range(4, 10):
        for j in range(14):
            point = center[r, j]
            label = None
            if not use[r, j]:
                tag = "missing"
            elif direction*(point[2] - site["seed"][0][2]) < 60:
                tag = "short"
            else:
                zyx = np.rint(point - ORIGIN).astype(int)[::-1]
                if (zyx < 0).any() or (zyx >= seg.shape).any():
                    tag = "outside"
                else:
                    label = int(seg[tuple(zyx)])
                    tag = ("background" if label == 0 else
                           "target" if label == site["instance"] else "other")
            categories.append(tag)
            labels.append(label)
    counts = {t: categories.count(t) for t in TAGS}
    if sum(counts.values()) != 84:
        raise RuntimeError("Incorrect denominator")
    return dict(counts=counts, target_fraction=counts["target"]/84,
                category=categories, label=labels)


def methods(pred):
    xyz, ok = pred["xyz"], pred["valid"]
    return {"straight": (pred["straight_xyz"], pred["straight_valid"]),
            "trace": (xyz, ok), "pitch20": (xyz[:, ::2], ok[:, ::2])}


def paris_case(seg, site, pred):
    grids = methods(pred)
    result = {name: score_slots(seg, site, *grid) for name, grid in grids.items()}
    _, keep = stations(*grids["trace"])
    result["pitch20_same_support"] = score_slots(seg, site, *grids["pitch20"], support=keep)
    return dict(instance=site["instance"], **result)


def paris_summary(cases):
    summary = {}
    for method in METHODS:
        counts = {t: sum(c[method]["counts"][t] for c in cases.values()) for t in TAGS}
        total = len(cases)*84
        if sum(counts.values()) != total:
            raise RuntimeError("Incomplete accounting")
        summary[method] = dict(counts=counts, total=total, target_fraction=counts["target"]/total)
    transitions = Counter((a, b) for c in cases.values() for a, b in
                          zip(c["straight"]["category"], c["trace"]["category"], strict=True))
    summary["straight_to_trace"] = {a: {b: transitions[a, b] for b in TAGS} for a in TAGS}
    return summary


def native_summary(cases):
    def precision(rows):
        return float(np.mean([r["reverse"]/r["predicted"] for r in rows])) if rows else None

    summary = {}
    for scroll in sorted(set(c["scroll"] for c in cases.values())):
        records = [c for c in cases.values() if c["scroll"] == scroll]
        summary[scroll] = {"starts": len(records)}
        for method in METHODS[:-1]:
            rows = [r[method] for r in records]
            active = [r for r in rows if r["predicted"]]
            pairs = [r for r in records if r[method]["predicted"] and r["straight"]["predicted"]]
            sums = {t: sum(r[t] for r in rows) for t in
                    ("off", "predicted", "reverse", "bad", "quads")}
            avg = {t: float(np.mean([r[t] for r in rows])) for t in
                   ("coverage", "within", "early", "late", "missed")}
            summary[scroll][method] = dict(**sums, **avg, active=len(active),
                precision=precision(active), paired_starts=len(pairs),
                paired_precision=precision([r[method] for r in pairs]),
                paired_straight_precision=precision([r["straight"] for r in pairs]),
                off_fraction=sums["off"]/sums["predicted"] if sums["predicted"] else None)
    return summary


def compare(actual, expected, key="scores"):
    """Fail on missing rows and integer differences, allow float roundoff."""
    if isinstance(expected, dict):
        if not isinstance(actual, dict) or actual.keys() != expected.keys():
            raise ValueError(f"{key}: missing or extra entries")
        for field in expected:
            compare(actual[field], expected[field], f"{key}.{field}")
    elif isinstance(expected, float):
        if actual is None or not math.isclose(actual, expected, rel_tol=0, abs_tol=1e-12):
            raise ValueError(f"{key}: {actual} differs from {expected}")
    elif actual != expected:
        raise ValueError(f"{key}: {actual} differs from {expected}")


def measure(study, sites, reference, predictions, *, panel_root=None, fetch=False):
    if sites.keys() != predictions.keys():
        raise ValueError("Missing or unexpected predictions")
    if study == "native":
        cases = {}
        for key, site in sites.items():
            ref = Reference(reference[key], site)
            scores = {name: ref.score(xyz, ok) for name, (xyz, ok) in methods(predictions[key]).items()}
            cases[key] = dict(scroll=site["scroll"], **scores)
        return dict(summary=native_summary(cases), cases=cases)

    from .sections import inspect_sections
    cases = {k: paris_case(reference, s, predictions[k]) for k, s in sites.items()}
    summary = paris_summary(cases)
    checks = inspect_sections(reference, sites, predictions, cases, panel_root, fetch)
    for row in cases.values():
        for method in METHODS:
            del row[method]["category"], row[method]["label"]
    return dict(summary=summary, cases=cases, sections=checks)


def evaluate(study, root, *, verify=False, panel=False, fetch=False):
    predictions = read_predictions(study, root)
    sites, reference = reconstruct(study, root)
    if digest(prompt_bytes(sites)) != PINS[study]:
        raise ValueError("Reconstructed references differ from the frozen prompt set")
    scores = measure(study, sites, reference, predictions,
                     panel_root=root if panel else None, fetch=fetch)
    (root / "scores.json").write_bytes(encode(scores))
    print(json.dumps(scores["summary"], indent=2))
    if verify:
        compare(scores, json.loads((HERE / f"{study}.json").read_bytes()))
        print(f"Verified the published scores for all {len(sites)} {study} starts")
