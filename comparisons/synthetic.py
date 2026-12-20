"""Cross-check only artificial meshes. Optional --python-only replaces njit by identity."""
import argparse
from pathlib import Path
import sys
import tempfile
from types import ModuleType

import check_mesh as check
import numpy as np


METRIC = "644e32f8afb24713cd15655d3234005e690b75fb170bbfd5538972c782dab77d"


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--python-only", action="store_true")
    args = cli.parse_args()
    if args.python_only:
        print("Synthetic validation only. Numba njit replaced by identity.", flush=True)
        stub = ModuleType("numba")
        stub.njit = lambda **kwargs: lambda f: f
        sys.modules["numba"] = stub
    with tempfile.TemporaryDirectory(dir=check.HERE) as temp:
        folder = Path(temp)
        check.os.environ["NUMBA_CACHE_DIR"] = str(folder/"numba")
        path = check.snapshot.PROJECT/"bench"/"metric.py"
        primary = check.load_module("primary_metric", path, check.pinned(path, METRIC))
        adapted = check.load_scorer()
        y, x = np.indices((123, 185))
        plane = np.stack((2*x + 100, 2*y + 100, 0*x + 750), axis=-1).astype("<f4")
        grid = plane.transpose(1, 0, 2).copy()
        xyz = plane[1::10, 2::5].astype("<f8")
        site = dict(heading=0, row=1, lo=2, hi=183, seed=xyz[0, ::6].tolist(),
                    grid_sha256=check.sha(grid))
        mask = np.ones(xyz.shape[:2], dtype=bool)
        hole = mask.copy()
        hole[6, 8] = False
        curved = grid.copy()
        curved[..., 2] += (.00006*(curved[..., 0]-250)*(curved[..., 1]-150)).astype("f")
        curved_xyz = curved.transpose(1, 0, 2)[1::10, 2::5].astype("<f8")
        variants = [
            ("plane", grid, site, xyz, mask, (1., 168, 0)),
            ("stopped", grid, site, xyz[:1], mask[:1], (0., 0, 0)),
            ("short", grid, site, xyz[:7], mask[:7], (6/16, 56, 0)),
            ("hole", grid, site, xyz, hole, None),
            ("distance4", grid, site, xyz+[0.,0.,4.], mask, (1., 168, 0)),
            ("distance8", grid, site, xyz+[0.,0.,8.], mask, (0., 0, 168)),
            ("reverse", grid, site, xyz[:, ::-1], mask, (0., 0, 0)),
            ("saddle", np.rot90(curved, -1), dict(site, heading=1), curved_xyz, mask, None),
        ]
        for label, raw, target, prediction, ok, known in variants:
            expected, detail = primary.score(raw, target, prediction, ok, diagnostics=True)
            actual, (d, dot, rd, rc) = check.compare(adapted, raw, target, prediction, ok)
            if actual != expected:
                raise ValueError(f"{label} score mismatch {actual} vs {expected}")
            if known and known != (actual["coverage"], actual["reverse"], actual["off"]):
                raise ValueError(f"{label} analytic test failed")
            for given, key in [(d, "distance"), (dot, "cosine"),
                               (rd, "reverse_distance"), (rc, "reverse_cosine")]:
                np.testing.assert_allclose(given, detail[key].ravel(), rtol=0., atol=1e-8)
            print(label, "all scores and diagnostics match", flush=True)
        np.save(folder/"grid.npy", grid)
        disagreement = np.zeros_like(mask, dtype="<f8")
        saved = check.sha(xyz.tobytes()+mask.tobytes()+disagreement.tobytes())
        np.savez(folder/"prediction.npz", xyz=xyz, valid=mask, disagreement=disagreement,
                 geometry=saved, limit=17.5)
        check.inputs(folder/"prediction.npz", folder/"grid.npy", site, None)
        for path, digest in [(folder/"grid.npy", "0"*64),
                             (check.HERE/"seed_surface_stub.py", "0"*64)]:
            try:
                check.pinned(path, digest)
            except ValueError:
                continue
            raise ValueError("Invalid source digest was accepted")
        print("Synthetic lattice round trip and SHA-256 rejection passed")


if __name__ == "__main__":
    main()
