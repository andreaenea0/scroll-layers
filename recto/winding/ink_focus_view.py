# SPDX-License-Identifier: MIT
"""Open a fresh native-coordinate VC3D project using its built-in object importer."""

import argparse
import json
import os
from pathlib import Path
import tempfile
import time
import uuid

import numpy as np
import tifffile

from . import ink_view


def coordinates(path):
    meta = json.loads((path / "meta.json").read_bytes())
    return meta, np.stack([tifffile.imread(path / (k + ".tif")) for k in "xyz"], -1)


def files(src):
    """Use only the grid names written by ink_focus."""
    spec = json.loads((src / "focus.json").read_bytes())
    if spec["mode"] == "collection":
        marks = json.loads((src / "guided/sheet.json").read_bytes())["marks_xyz"]
        center = np.array(marks[0])
        paths = [src / "guided/sheet.tifxyz"]
    elif spec["mode"] == "mark":
        center = np.array(spec["focus_xyz"])
        paths = [src / "patch.tifxyz"]
    elif spec["mode"] == "focus":
        center = np.array(spec["focus_xyz"])
        paths = []
        for i, record in enumerate(spec["proposals"], 1):
            if record["file"] is None:
                continue
            name = f"rank-{i:02d}.tifxyz"
            if i > 3 or record["file"] != name or record["rank"] != i:
                raise ValueError("Check proposal rank")
            paths.append(src / "surfaces" / name)
    else:
        raise ValueError("Unknown input mode")
    shape = np.array(spec["shape_zyx"])
    low = np.array(spec["origin_zyx"])
    end = low + spec["size_zyx"]
    if (center.shape != (3,) or not np.isfinite(center).all() or
            not np.all((center[::-1] >= low) & (center[::-1] < end))):
        raise ValueError("Focus is outside the requested CT")
    ids = []
    for path in paths:
        meta, xyz = coordinates(path)
        key = str(uuid.UUID(meta["uuid"]))
        if meta.get("volume") != spec["volume"] or key in ids:
            raise ValueError("Surface identity or CT mismatch")
        keep = (xyz >= 0).all(-1)
        if not keep.any() or not (xyz[~keep] == -1).all():
            raise ValueError("Check missing XYZ markers")
        zyx = xyz[keep, ::-1]
        if not ((zyx >= low) & (zyx < end) & (zyx < shape)).all():
            raise ValueError("Surface extends beyond CT")
        ids.append(key)
    return spec, dict(zip("xyz", center.tolist())), dict(zip(ids, paths))


def compare(source, exported):
    meta, xyz = coordinates(source)
    saved, check = coordinates(exported)
    if meta["uuid"] != saved["uuid"] or check.shape != xyz.shape:
        raise ValueError("UUID or shape changed in VC3D")
    a, b = (np.all(p >= 0, axis=-1) for p in (xyz, check))
    if not np.array_equal(a, b) or not np.array_equal(xyz[a], check[b]):
        raise ValueError("Changed XYZ or missing positions in VC3D")
    return dict(uuid=saved["uuid"], vertices=int(a.sum()), invalid=int((~a).sum()))


class ImportViewer(ink_view.Viewer):
    def job(self, method, **params):
        task = self.request(method, **params)
        timeout = time.monotonic() + 60
        while True:
            status = self.request("job.status", jobId=task["jobId"])
            if status["state"] == "succeeded":
                return status["result"]
            if status["state"] != "running" or time.monotonic() > timeout:
                raise RuntimeError(f"VC3D {method} failed or timed out: {status}")
            time.sleep(0.1)

    def objects(self, path, kind, expected):
        result = self.job("objects.import", path=str(path), kind=kind,
                          bind={"scale": 1.0}, tags=["scroll-layers", path.name])
        if (result.get("existing") or result.get("problems") or result.get("cancelled")
                or result.get("fatalError") or result["uuids"] != [expected]):
            raise RuntimeError(f"Check imported {kind} identity: {result}")
        return result

    def focus(self, center):
        """Apply two Ctrl clicks in orthogonal planes. Pan alone leaves the depth unchanged."""
        self.request("viewer.set_axis_aligned_slices", enabled=True)
        for surface, axis in (("xy plane", "z"), ("seg xz", "y")):
            state = self.request("state.get")
            if any(state.get(k) for k in ("manualAddMode", "correctionsPointMode",
                                          "segmentationEditingEnabled")):
                raise RuntimeError("Disable editing before setting Focus")
            current = state["focusPoi"]["position"]
            viewer = next(v["viewerId"] for v in state["viewers"] if v["surfName"] == surface)
            point = dict(center)
            point[axis] = current[axis]
            self.request("viewer.center_on_point", viewer=viewer, point=point)
            self.request("canvas.click", viewer=viewer, position=point, space="volume",
                         button="left", modifiers=["ctrl"])
            until = time.monotonic() + 4
            while True:
                actual = self.request("state.get")["focusPoi"]["position"]
                if all(abs(actual[k] - point[k]) < 0.1 for k in "xyz"):
                    break
                if time.monotonic() > until:
                    raise RuntimeError(f"VC3D focus did not move to {point}, got {actual}")
                time.sleep(0.05)
        if not all(abs(actual[k] - center[k]) < 0.1 for k in "xyz"):
            raise RuntimeError("VC3D focus is outside the requested position")
        return actual

    def show(self, pid, ct, ink, details):
        project, scratch, check, reopen = details
        src = ct.parent
        spec, center, items = files(src)
        hello = self.request("ping")
        if hello.get("protocolVersion") != 2 or int(hello["pid"]) != pid:
            raise RuntimeError("Expected the newly started VC3D application")
        desc = self.request("rpc.describe", prefix="objects.")["methods"]
        if not {"objects.import", "objects.export"}.issubset(desc):
            raise RuntimeError("This VC3D predates the native importer. Use a newer build or File > Object Store.")
        manifest = project.parent / "import.json"
        if reopen:
            saved = json.loads(manifest.read_bytes())
            if saved["source"] != str(src) or saved["volume"] != spec["volume"]:
                raise ValueError("Reopen the original source folder only")
        else:
            self.request("project.create", path=str(project), volume=str(ct))
        self.request("volume.open", path=str(project))
        base = self.request("volume.list")["currentVolumeId"]
        if base != spec["volume"]:
            raise ValueError(f"Check VC3D volume ID: {base}")
        report = dict(app=hello["version"], volume=base, editable_grids=len(items))
        report.update(source=str(src), reopened=reopen)
        if not reopen:
            for oid, path in items.items():
                self.objects(path, "surface", oid)
        points = src / "review.json"
        if spec.get("review_points") and not reopen:
            doc = json.loads(points.read_bytes())
            group, = doc["collections"].values()
            if doc["coordinates"]["volume_uuid"] != base or len(group["points"]) != spec["review_points"]:
                raise ValueError("Check review points")
            self.objects(points, "point_collection", group["uuid"])
            report["review_points"] = spec["review_points"]
        if ink is not None:
            if reopen:
                overlay = saved["overlay"]
                if overlay not in self.request("volume.list")["volumeIds"]:
                    raise ValueError("Missing original overlay in this project")
            else:
                result = self.job("volume.attach", location=str(ink), tags=["role:overlay"])
                overlay = result["volumeId"]
            if overlay == base:
                raise ValueError("Score and CT must have different identities")
            self.request("viewer.set_overlay", volumeId=overlay, colormap="magenta",
                         opacity=0.6, window=dict(low=1, high=255),
                         intensityAsAlpha=True, composite=dict(enabled=False))
            state = self.request("viewer.get_overlay")
            if state["volumeId"] != overlay or not state["intensityAsAlpha"]:
                raise ValueError("Ink overlay did not activate")
            report["overlay"] = overlay
        if self.request("volume.list")["currentVolumeId"] != base:
            raise RuntimeError("Primary volume changed during import")
        if items:
            deadline = time.monotonic() + 30
            while True:
                data = self.request("segments.list")
                loaded = {x["id"] for x in data["segments"] if x["bound"]}
                if not data.get("loading") and set(items).issubset(loaded):
                    break
                if time.monotonic() > deadline:
                    raise RuntimeError(f"Surface binding failed: {loaded}")
                time.sleep(0.1)
            first = next(iter(items))
            self.request("segments.activate", segmentId=first)
            planes = self.request("viewer.set_intersects", surfaceIds=[first])
            if (self.request("state.get")["activeSurface"]["id"] != first
                    or first not in planes["surfaceIds"]):
                raise ValueError("Active surface or intersections changed")
            report.update(active_surface=first, intersection_views=planes["appliedToViewers"])
        report["center_xyz"] = center
        report["focus_xyz"] = self.focus(center)
        if check and not reopen:
            report["verified"] = []
            for key, path in items.items():
                target = scratch / f"{key}.tifxyz"
                self.job("objects.export", uuid=key, path=str(target))
                report["verified"].append(compare(path, target))
            if items:
                self.request("segmentation.enable_editing", enabled=True)
                self.request("segmentation.enable_editing", enabled=False)
        if not reopen:
            with manifest.open("x") as f:
                json.dump(report, f, indent=2, allow_nan=False)
        return report


def open_project(src, dest, command, offscreen=False, reopen=False):
    """Start a new process for our own review project. Never attach to a running session."""
    src = Path(src).resolve(strict=True)
    spec, _, _ = files(src)
    if not os.access(command[0], os.X_OK) or not Path(command[0]).is_file():
        raise ValueError("Choose your executable VC3D build")
    dest = Path(dest).resolve()
    if reopen:
        if not (dest / "review.vcproj").exists() or not (dest / "import.json").is_file():
            raise ValueError("Missing original review project or import report")
    else:
        dest.mkdir(exist_ok=False, parents=True)
    ct = src / "ct.zarr"
    ink = src / "ink.zarr" if spec["mode"] == "focus" else None
    with tempfile.TemporaryDirectory(prefix="sl-", dir="/tmp") as work:
        options = (dest / "review.vcproj", Path(work), offscreen, reopen)
        ink_view.launch(command, ct, ink, Path(work), offscreen, options, viewer=ImportViewer)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path, help="Completed ink_focus folder")
    p.add_argument("output", type=Path, help="Review project folder, new unless --reopen")
    choices = p.add_mutually_exclusive_group(required=True)
    choices.add_argument("--vc3d", type=Path, help="VC3D executable")
    choices.add_argument("--appimage", type=Path, help="Extracted AppRun")
    p.add_argument("--offscreen", action="store_true", help="No GUI, also check grids on first import")
    p.add_argument("--reopen", action="store_true", help="Restore Focus without reimporting surfaces")
    a = p.parse_args()
    command = [str(a.vc3d.resolve())] if a.vc3d else [str(a.appimage.resolve()), "VC3D"]
    open_project(a.source, a.output, command, a.offscreen, a.reopen)


if __name__ == "__main__":
    main()
