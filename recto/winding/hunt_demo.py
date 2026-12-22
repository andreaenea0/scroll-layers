"""Take a fixed public PHerc. 841 CT crop to three editable review candidates."""

import argparse
import hashlib
import json
from pathlib import Path
import sys
import shutil
import tempfile
import time
import numpy as np
from . import ink_setup

ORIGIN = np.array([14208, 4032, 3456])
VOLUME = "20250821151531"
CROP = "7616da5964dddff2b255e97e269e3062c253f58dbbd8bd5fd421525d90b00845"


def get_source(cache, fetch):
    from .disk_ct import volume
    from .ink_tiles import readcube

    ct = volume("PHerc0841", VOLUME, cache, fetch)
    raw = readcube(ct, ORIGIN)
    if hashlib.sha256(raw.tobytes()).hexdigest() != CROP:
        raise ValueError("PHerc. 841 raw crop checksum mismatch")
    return raw


def run(out, cache, fetch, threads, app=None, offscreen=False, fp32=False):
    """Use a fresh output folder, with an optional isolated viewer project."""
    from . import ink_hunt, ink_volume
    from .ink_cube import InkCube

    started = time.perf_counter()
    if out.exists():
        raise FileExistsError(out)
    tree = cache / "villa-reader"
    if not fetch and any(not (tree / name).is_file() for name in ink_setup.FILES):
        raise ValueError("Missing Villa reader sources. Use --fetch to populate the cache.")
    ink_setup.install(tree)
    sys.path.insert(0, str(tree.resolve()))
    from .ink_argus import reader

    print("Checking the 256-cubed scan crop and the model", flush=True)
    if app is not None:
        from . import ink_store

        headers = cache / "store-headers"
        ink_store.headers(headers, fetch)
    raw = get_source(cache, fetch)
    net = reader(cache / "argus-v3.pth", fetch=fetch, threads=threads, fp32=fp32)
    print("Computing 3D ink scores on CPU", flush=True)
    field = InkCube(raw, None, net)
    scores, levels = ink_hunt.sample(field)
    candidates = list(ink_hunt.propose(field.leaves, scores, levels, limit=3))
    if len(candidates) != 3:
        raise ValueError("Expected three surfaces for this example")
    result = ink_hunt.write(out, candidates, ORIGIN, VOLUME, raw)
    if any(entry["faces"] <= 0 for entry in result["proposals"]):
        raise ValueError("Check proposal grids")
    review = out / "review"
    result["review_points"] = ink_volume.export(review, raw, field.dense(), ORIGIN, 9.366)
    result["elapsed_seconds"] = round(time.perf_counter() - started, 2)
    print(json.dumps(result), flush=True)
    if app is None:
        return
    from . import ink_store, ink_view

    print("Building the VC3D helper for this review", flush=True)
    build = out / "store"
    build.mkdir()
    for name in ink_store.HEADERS:
        dst = build / "include" / name
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(headers / name, dst)
    writer = ink_store.compile_writer(build, app, False)
    ct, ink = ink_view.prepare(review, out / "project")
    items = ink_store.create(review, ct, app, writer, out)
    with tempfile.TemporaryDirectory(prefix="sl-", dir="/tmp") as name:
        ink_view.launch([str(app), "VC3D"], ct, ink, Path(name), offscreen, items)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path, help="New review folder")
    p.add_argument("--cache", type=Path, default=Path("cache"))
    p.add_argument(
        "--fetch", action="store_true", help="Fetch and verify reader sources, model and CT"
    )
    p.add_argument("--threads", type=int, default=1)
    p.add_argument(
        "--appimage", type=Path, help="Optional path to the pinned extracted Linux AppRun"
    )
    p.add_argument(
        "--offscreen", action="store_true", help="Prepare a VC3D project then close the viewer"
    )
    p.add_argument("--fp32", action="store_true", help="Use float32 on CPUs without fast bfloat16")
    a = p.parse_args()
    if a.threads < 1 or a.output.exists():
        p.error("Use a new folder and positive thread count")
    app = None
    if a.appimage:
        from .ink_store import libraries

        app = a.appimage.resolve(strict=True)
        libraries(app)
    if a.offscreen and not app:
        p.error("Use --offscreen with --appimage")
    run(a.output.resolve(), a.cache.resolve(), a.fetch, a.threads, app, a.offscreen, fp32=a.fp32)


if __name__ == "__main__":
    main()
