# SPDX-License-Identifier: MIT
"""Open a second-mark request or its corrected surface on the original Ink Focus CT."""

import argparse
import hashlib
import json
from pathlib import Path
import shutil
import uuid

import numpy as np
from .ink_steer import Guide, sample
from .ink_trace import export


def collection(volume, points, confirmed):
    names = ("First mark and inspection location", "Two fixed marks")
    group = dict(uuid=str(uuid.uuid4()), name=names[int(confirmed)],
                 points={str(i+1):dict(p=p, creation_time=0, wind_a=None)
                         for i,p in enumerate(points)},
                 metadata=dict(winding_is_absolute=False), color=[1., .58, .08])
    return dict(vc_pointcollections_json_version="1", collections={"1": group},
                coordinates=dict(volume_uuid=volume, scale_factor=1.))


def run(src, out, *, xyz=None, rank=None, confirm=None):
    """Use just the CT and a selected mark. Keep the ink overlay for display."""
    from .ink_region import source
    from .ink_focus import save

    src = Path(src).resolve(strict=True)
    out = Path(out).resolve()
    if out.exists() or out.is_relative_to(src):
        raise ValueError("Choose a new folder outside the source")
    spec = json.loads((src/"focus.json").read_bytes())
    if spec["mode"] != "focus" or spec["size_zyx"] != [256]*3:
        raise ValueError("Start with an ink_focus search folder")
    if (rank is None) == (xyz is None):
        raise ValueError("Specify a single start point or rank")
    if rank is not None:
        chosen, = [r for r in spec["proposals"] if r["rank"] == rank and r["file"]]
        xyz = chosen["xyz"]
    start = np.array(spec["origin_zyx"], int)
    cube = np.ascontiguousarray(source(src/"ct.zarr")[tuple(slice(i,i+256) for i in start)])
    if cube.shape != (256,)*3 or cube.dtype != np.uint8 or hashlib.sha256(cube).hexdigest() != spec["raw_sha256"]:
        raise ValueError("Check original focus CT and origin")
    seed = np.asarray(xyz, float)[::-1] - start
    guide = Guide(cube, seed)
    suggested = guide.request()
    if suggested is None and confirm is None:
        raise ValueError("No second location in the interior. Move the initial mark.")
    checked = confirm is not None
    target = np.asarray(confirm, float)[::-1] - start if checked else suggested
    grid = guide.apply(target) if checked else guide.mesh
    def native(p):
        return (p+start)[::-1].tolist()
    a, b = native(seed), native(target)
    result = dict(state="corrected" if checked else "inspect", initial_xyz=a,
                  search_rank=rank, suggested_xyz=native(suggested) if suggested is not None else None,
                  confirmed_xyz=b if checked else None)
    if checked:
        h = (guide.mesh-guide.chart.center) @ guide.normal
        result["depth_change"] = float((target-guide.chart.center) @ guide.normal -
                                       sample(h, guide.project(target)))
    out.mkdir(parents=True)
    folder = out/"surfaces"/"rank-01.tifxyz"
    details = export(folder, grid, start, spec["volume"])
    if checked:
        actual = ((grid+start).astype("f4").astype(float)-start-guide.chart.center) @ guide.normal
        errors = [abs(float(sample(actual, guide.project(p)) - (p-guide.chart.center) @ guide.normal))
                  for p in (target, seed)]
        result["max_depth_error"] = max(errors)
        if not np.all(np.isfinite(errors)) or max(errors) > .01:
            raise ValueError("Check mark coordinates after export")
    for volume in ("ct.zarr","ink.zarr"):
        shutil.copytree(src/volume, out/volume)
    save(out/"review.json", collection(spec["volume"], (a,b), checked))
    spec.update(focus_xyz=b, review_points=2, steer=result,
                proposals=[dict(rank=1, xyz=a, file=folder.name, **details)])
    save(out/"focus.json",spec)
    return dict(**result, **details)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("search", type=Path, help="Original ink_focus search")
    parser.add_argument("output", type=Path, help="New folder for ink_focus_view")
    g = parser.add_mutually_exclusive_group(required=True)
    g.add_argument("--rank", type=int, choices=(1,2,3))
    g.add_argument("--xyz", type=float, nargs=3, metavar=("X","Y","Z"), help="First point, native XYZ")
    parser.add_argument("--confirm", type=float, nargs=3, metavar=("X","Y","Z"),
                        help="Actual second mark from CT, native XYZ")
    a = parser.parse_args()
    print(json.dumps(run(a.search, a.output, xyz=a.xyz, rank=a.rank, confirm=a.confirm),
                     allow_nan=False, indent=2))


if __name__ == "__main__":
    main()
