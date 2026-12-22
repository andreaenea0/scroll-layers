"""Open a new, crop-local CT and score project in a separate Linux VC3D process.

The viewer creates its own object store. The bridge is enabled for this process
only. We never discover another session or change an existing project.
"""

import argparse
import json
import os
import socket
import subprocess
import tempfile
import time
from pathlib import Path

import numpy as np
import zarr

from .ink_overlay import write_overlay


def prepare(review, dest):
    """Make two self-contained 3D arrays in one local coordinate frame."""
    cube = zarr.open_group(str(review / "cube.ome.zarr"), mode="r")
    info = cube.attrs["scroll_layers"]
    array = cube["0"]
    if (
        info.get("axes") != "czyx"
        or info.get("channels") != ["raw_ct", "ink_score"]
        or array.shape != (2, 256, 256, 256)
    ):
        raise ValueError("Choose a review from ink_volume")
    raw = array[0]
    if not np.array_equal(raw, raw.astype("u1")):
        raise ValueError("Expected uint8 CT values")
    dest.mkdir(parents=True, exist_ok=False)
    ct, ink = dest / "ct.zarr", dest / "ink.zarr"
    group = zarr.open_group(str(ct), mode="w-", zarr_format=2)
    a = group.create_array(
        "0",
        shape=raw.shape,
        chunks=(64, 64, 64),
        dtype="u1",
        compressor=None,
        chunk_key_encoding={"name": "v2", "separator": "/"},
    )
    a[:] = raw.astype("u1")
    write_overlay(ink, array[1], (0, 0, 0), raw.shape)
    origin = np.asarray(info["origin_zyx"])
    if origin.shape != (3,) or origin.dtype.kind not in "iu" or origin.min() < 0:
        raise ValueError("Check input origin")
    offset = dict(
        add_to_local_xyz=origin[::-1].tolist(),
        voxel_um=info["voxel_um"],
        frame="Local XYZ, 0 through 255. Add the offset to recover native CT indices.",
    )
    (dest / "coordinates.json").write_text(json.dumps(offset, indent=2) + "\n")
    return ct, ink


class Viewer:
    """Small client for the documented VC3D Agent Bridge v2."""

    def __init__(self, sock, stream):
        self.sock, self.stream = sock, stream
        self.seq = 0

    def request(self, method, **params):
        self.seq += 1
        data = dict(jsonrpc="2.0", id=self.seq, method=method, params=params)
        self.sock.sendall((json.dumps(data) + "\n").encode())
        while True:
            line = self.stream.readline(1024 * 1024)
            if not line:
                raise RuntimeError("VC3D closed the project connection")
            reply = json.loads(line)
            if reply.get("id") != self.seq:
                continue
            if "error" in reply:
                raise RuntimeError(f"{method} failed in VC3D: {reply['error']}")
            return reply["result"]

    def show(self, pid, ct, ink, surfaces=None):
        hello = self.request("ping")
        if hello.get("protocolVersion") != 2 or int(hello["pid"]) != pid:
            raise ValueError("Expected the newly started VC3D process with protocol v2")
        project = str(ct.parent / "ink-cube.vcproj")
        extra = {} if surfaces is None else dict(store=str(surfaces[0]))
        self.request("project.create", path=project, volume=str(ct), **extra)
        self.request("volume.open", path=project)
        base = self.request("volume.list")["currentVolumeId"]
        task = self.request("volume.attach", location=str(ink), tags=["role:overlay"])
        deadline = time.monotonic() + 40
        while True:
            result = self.request("job.status", jobId=task["jobId"])
            if result["state"] == "succeeded":
                break
            if result["state"] != "running" or time.monotonic() > deadline:
                raise RuntimeError("VC3D failed to attach the new score overlay")
            time.sleep(0.1)
        volume_id = result["result"]["volumeId"]
        self.request(
            "viewer.set_overlay",
            volumeId=volume_id,
            colormap="magenta",
            opacity=0.6,
            window=dict(low=1, high=255),
            intensityAsAlpha=True,
            composite=dict(enabled=False),
        )
        after = self.request("volume.list")
        layer = self.request("viewer.get_overlay")
        if (
            after["currentVolumeId"] != base
            or base == volume_id
            or layer["volumeId"] != volume_id
            or not layer["intensityAsAlpha"]
            or abs(layer["opacity"] - 0.6) > 1e-4
        ):
            raise RuntimeError("Check the active volume and overlay in VC3D")
        report = dict(project=project, version=hello["version"], active=True)
        if surfaces is not None:
            _, ids = surfaces
            deadline = time.monotonic() + 35
            while True:
                available = self.request("segments.list")
                if not available.get("loading"):
                    break
                if time.monotonic() > deadline:
                    raise RuntimeError("The new surfaces have not loaded")
                time.sleep(0.1)
            if set(ids) != {x["id"] for x in available["segments"] if x["bound"]}:
                raise RuntimeError("Check surface binding in the new project")
            self.request("segments.activate", segmentId=ids[0])
            intersections = self.request("viewer.set_intersects", surfaceIds=[ids[0]])
            if (
                self.request("state.get")["activeSurface"]["id"] != ids[0]
                or ids[0] not in intersections["surfaceIds"]
            ):
                raise RuntimeError("The first candidate is not active")
            report.update(
                surfaces=len(ids),
                active_surface=ids[0],
                intersection_views=intersections["appliedToViewers"],
            )
        return report


def launch(command, ct, ink, tmp, offscreen, surfaces=None, viewer=Viewer):
    address = tmp / "viewer"
    settings = tmp / "config"
    settings.mkdir()
    (settings / "VC3D.ini").write_text(
        f"[viewer]\nusername=ink-review\nremote_cache_dir={tmp / 'cache'}\n"
        "[project]\nshow_open_data_catalog_on_startup=false\nauto_open=0\n"
    )
    env = dict(
        os.environ,
        VC3D_CONFIG_DIR=str(settings),
        XDG_CONFIG_HOME=str(settings),
        XDG_DATA_HOME=str(tmp / "data"),
        XDG_CACHE_HOME=str(tmp / "cache"),
    )
    if offscreen:
        env.update(QT_QPA_PLATFORM="offscreen", HOME=str(tmp), XDG_RUNTIME_DIR=str(tmp))
    args = [*command, "--agent-bridge-name", str(address), "--cache-size", "1"]
    proc = subprocess.Popen(args, env=env)
    try:
        until = time.monotonic() + 45
        while not address.is_socket():
            if proc.poll() is not None or time.monotonic() > until:
                raise RuntimeError("The new viewer did not start its local bridge")
            time.sleep(0.05)
        with socket.socket(socket.AF_UNIX, socket.SOCK_STREAM) as sock:
            sock.settimeout(45)
            sock.connect(str(address))
            with sock.makefile("rb") as stream:
                report = viewer(sock, stream).show(proc.pid, ct, ink, surfaces)
        print(json.dumps(report), flush=True)
        if not offscreen:
            proc.wait()
    finally:
        if offscreen and proc.poll() is None:
            proc.terminate()
            proc.wait(timeout=15)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("review", type=Path, help="Existing ink_volume review folder")
    parser.add_argument("out", type=Path, help="New folder for a local-coordinate project")
    binaries = parser.add_mutually_exclusive_group(required=True)
    binaries.add_argument("--appimage", type=Path, help="VC3D AppImage or extracted AppRun")
    binaries.add_argument("--vc3d", type=Path, help="Standalone VC3D executable")
    parser.add_argument(
        "--offscreen", action="store_true", help="Prepare and check the project without a display"
    )
    choose = parser.add_mutually_exclusive_group()
    choose.add_argument(
        "--peak", type=int, help="Also trace this 1-based Ink Cube peak in the review"
    )
    choose.add_argument("--hunt", type=Path, help="Also load this folder of Ink Hunt grids")
    parser.add_argument(
        "--writer", type=Path, help="Optional ink-store helper compiled with ink_store"
    )
    args = parser.parse_args()
    attach = args.peak is not None or args.hunt is not None
    if attach != (args.writer is not None) or (attach and not args.appimage):
        parser.error("Use --peak or --hunt together with --writer and the extracted --appimage")
    command = [str(args.vc3d.resolve())] if args.vc3d else [str(args.appimage.resolve()), "VC3D"]
    if not os.access(command[0], os.X_OK) or not Path(command[0]).is_file():
        parser.error("Choose an executable VC3D build supporting Agent Bridge v2")
    ct, ink = prepare(args.review, args.out.resolve())
    surfaces = None
    if attach:
        from .ink_store import create

        surfaces = create(args.review, ct, args.appimage, args.writer, args.hunt, args.peak)
    with tempfile.TemporaryDirectory(prefix="sl-", dir="/tmp") as name:
        launch(command, ct, ink, Path(name), args.offscreen, surfaces)


if __name__ == "__main__":
    main()
