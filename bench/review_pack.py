"""Pack the PHerc0211 CT result with five linked, local cross-section checks."""
import argparse
from base64 import b64encode
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import uuid
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

import numpy as np

from scroll_layers._geometry import quadrilaterals
from scroll_layers.points import read_collections
from scroll_layers.review import markers, rank
from scroll_layers.span import Guides
from scroll_layers.tifxyz import read_tifxyz, write_tifxyz
from scroll_layers.volume import PublicScan
from .guide_panels import surface
from .panels import Blocks, section, xy_crop
from .span_score import read_prediction
from .wide_example import VOLUME, VOXEL, reference, reference_crop
from .review_page import HTML

ROOT = Path(__file__).resolve().parents[1]
KEY = "211-5s"
ACQ = "20250821151803"
Z_OFFSETS = (-6, -2, 0, 2, 6)
TILES = 5
NATIVE = ("x.tif", "y.tif", "z.tif", "mask.tif", "meta.json")
FOLDER = "PHerc0211-Scroll-Layers.tifxyz"


def load_run(folder):
    specs = json.loads((folder/"guides.json").read_bytes())[KEY]
    g = Guides(specs["rows"], specs["cols"], specs["xyz"])
    arrays, measure = read_prediction(folder/KEY, g, VOLUME)
    published = json.loads((ROOT/"evidence/revised/registered-0211.json").read_bytes())[KEY]
    for k in ("fit", "anchors_sha256", "array_sha256", "windows", "volume"):
        if published["measurement"][k] != measure[k]:
            raise ValueError(f"Different public example at {k}")
    x, valid, data = read_tifxyz(folder/KEY/"surface.tifxyz")
    if (not np.array_equal(x, arrays["solution"]) or not np.array_equal(valid, arrays["valid"])
            or int(quadrilaterals(valid).sum()) != 15339 or data["acquisition"] != VOLUME):
        raise ValueError("Check proposed coordinates, mask and acquisition")
    return arrays, measure


def locations(arrays):
    """Select one high-priority location per fifth from predictions alone."""
    p, valid = arrays["solution"], arrays["valid"]
    queue = rank(p, valid, arrays["risk"])
    h, w = valid.shape
    edges = np.linspace(0, w-1, TILES+1)
    result = []
    for a, b in zip(edges, edges[1:]):
        row = next(site for site in queue if a <= site["col"] < b and
                   6 <= site["col"] < w-6 and 4 <= site["row"] < h-4)
        result.append(row)
    return result


def gray(image):
    buf = BytesIO()
    image.convert("L").save(buf, format="PNG", optimize=True)
    return b64encode(buf.getvalue()).decode("ascii")


def lines(grid, origin, z, width, height):
    edges = section(grid, z)-np.asarray(origin)+.5
    use = ((edges.max(1) >= 0.) & (edges.min(1) <= [width, height])).all(1)
    return np.round(edges[use].reshape(-1, 4), 2).tolist()


def sample(run, cache, fetch):
    arrays, measure = load_run(run)
    selected = locations(arrays)
    solution = arrays["solution"].astype(float)
    smooth = arrays["spline"].astype(float)
    # The reference enters only for an optional overlay after site selection.
    truth = reference_crop(reference(cache, fetch), KEY)
    reader = Blocks(PublicScan(VOLUME, cache, fetch=fetch), memory=False)
    h, w = np.subtract(solution.shape[:2], 1)
    grids = [smooth, solution]
    maps = [gray(surface(p, reader, (0, 0, w, h), (970, 180))) for p in grids]
    records = []
    width, height = 256, 128
    for site in selected:
        row, col = site["row"], site["col"]
        xyz = solution[row, col]
        if not np.array_equal(xyz, site["xyz"]):
            raise ValueError("Review point drift")
        box = (col-5, row-3.5, col+5, row+3.5)
        order = [0, 1]
        views = [gray(surface(grids[j], reader, box, (200, 140))) for j in order]
        cuts = []
        # Equal treatment of the two proposed positions. The exported marker
        # stays on the actual mesh, while CT sections use this common center.
        other = smooth[row, col]
        if (other < 0.).any() or not np.isfinite(other).all():
            raise ValueError("Missing second proposal at the review site")
        center = (xyz+other)*.5
        for dz in Z_OFFSETS:
            raw, origin, z = xy_crop(reader, center+[0, 0, dz], width, height)
            strokes = [lines(p, origin, z, width, height)
                       for p in (grids[order[0]], grids[order[1]], truth)]
            cuts.append(dict(z=int(z), image=gray(raw), lines=strokes))
        records.append(dict(row=row, col=col, xyz=xyz.tolist(), origin=origin.tolist(),
                            views=views, methods=order, cuts=cuts))
    return dict(scan="PHerc0211", volume=VOLUME, spacing=VOXEL, shape=[int(h), int(w)],
                maps=maps, width=width, height=height, sites=records,
                geometry=measure["array_sha256"]["solution"])


def encode(value):
    return json.dumps(value, separators=(",", ":"), allow_nan=False, sort_keys=True)


def marker_data(selected, seed):
    data = markers(selected, 100)
    single = data["collections"]["1"]
    single["uuid"] = str(uuid.uuid5(uuid.NAMESPACE_URL, seed+"/review"))
    single["name"] = "PHerc0211 checks 1 to 5"
    return data

def instructions():
    return f"""PHerc. 211    |    Scroll Layers    |    211-5s

1. Open review.html after extracting the archive. It works offline in a
   modern web browser. It contains two surface views and the same five
   measured XY sections per site. Step through the planes and toggle the
   colored lines. A/B order is shuffled on opening. The green line is an
   optional reference. Choose a response or leave any site unreviewed.
   Save review JSON before closing or reloading. It contains choices,
   optional notes, method order and whether names or the reference were
   displayed at each site before that vote. All choices stay on this device.

2. To inspect the proposed mesh in VC3D, open a separate workspace for
   PHerc0211, scan {ACQ}, native level zero at {VOXEL:g} micrometers.
   Use the entire {FOLDER} directory. The five locations are in the
   VC3D point collection inspect.json. To navigate directly, click the
   integer Focus XYZ in the offline viewer and copy it to the VC3D Focus
   field. Press Enter. Use axis-aligned slice planes and compare the same
   native XY section. Its center is midway between the two proposals,
   so the vertex in the point collection may be slightly off that plane.
   Do not merge the surface before inspecting the path in 3D. A review
   JSON exported from the browser is separate from the point collection.

3. The proposal came from 490 positions on five guide curves sampled from
   a published trace. The second method interpolates the same landmarks.
   The five sites are high-priority review locations, one per equal band
   across the grid. They are selected from the fit without scoring.
   A visible mismatch is worth checking in the volume. A visible match
   cannot establish winding identity. This is a development example.

Data and changes

Native scan {VOLUME}
Reference segment 20261028201525, crop1711-lines123-v9
Source https://scrollprize.org/data_browser/PHerc0211

Giorgio Angelotti, Stephen Parsons, Sean Johnson, Elian Rafael Dal Prà,
Johannes Rudolph, Paul Tafforeau, Alessandro Mirone, Paul Henderson,
Hendrik Schilling, Forrest McDonald, David Josey, Youssef Nader,
C. Seth Parker, W. Brent Seales. Vesuvius Challenge - CT Scans of
Herculaneum Papyri. Vesuvius Challenge.
Vesuvius Challenge open data and derivatives under CC BY-NC 4.0
https://creativecommons.org/licenses/by-nc/4.0/

Changes include sampling landmarks, fitting a surface, selecting points,
linear display windowing to 36–178, resampling CT and drawing intersections.
Masked cells are hatched. No gray values are inferred in absent cells.
Keep this attribution with redistributed figures and data.

Code and usage https://github.com/andreaenea0/scroll-layers
See DATA_SOURCES.md and docs/spans.md. The included viewer code is MIT
licensed. The numerical mesh and measured images have the terms above.
"""


def verify_packet(files, arrays, selected):
    allowed = {"README.txt", "LICENSE", "inspect.json", "review.html"}
    allowed.update(FOLDER+"/"+part for part in NATIVE)
    if set(files) != allowed:
        raise ValueError("Unexpected packet files")
    with TemporaryDirectory() as work:
        root = Path(work)
        for k in allowed:
            path = root/k
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(files[k])
        p, ok, meta = read_tifxyz(root/FOLDER)
        if (not np.array_equal(p, arrays["solution"]) or
                not np.array_equal(ok, arrays["valid"]) or meta["acquisition"] != VOLUME):
            raise ValueError("Changed exported geometry")
        group = read_collections(root/"inspect.json")[1]
        if len(group["points"]) != TILES:
            raise ValueError("Incomplete review markers")
        for i, site in enumerate(selected, 1):
            xyz = group["points"][str(i)]["p"]
            if not np.array_equal(xyz, p[site["row"], site["col"]]):
                raise ValueError("Changed marker coordinates")


def package(run, data, out):
    arrays, measure = load_run(run)
    selected = locations(arrays)
    seed = measure["array_sha256"]["solution"]
    if (data["geometry"] != seed or data["volume"] != VOLUME or len(data["sites"]) != TILES
            or any(t["xyz"] != s["xyz"] for t, s in zip(data["sites"], selected))):
        raise ValueError("Case mismatch")
    if "<" in encode(data) or HTML.count("@@SAMPLE@@") != 1:
        raise ValueError("Check embedded data")
    html = HTML.replace("@@SAMPLE@@", encode(data))
    files = {"README.txt": instructions().encode(), "LICENSE": (ROOT/"LICENSE").read_bytes(),
             "inspect.json": (encode(marker_data(selected, seed))+"\n").encode(),
             "review.html": html.encode()}
    with TemporaryDirectory() as work:
        dest = Path(work)/FOLDER
        meta = write_tifxyz(dest, arrays["solution"], arrays["valid"], pitch=(20., 20.),
                            voxel_um=VOXEL, metadata=dict(acquisition=VOLUME,
                            guides_sha256=measure["anchors_sha256"]))
        # A stable UUID for a fixed demo, independent of temporary paths.
        meta["uuid"] = str(uuid.uuid5(uuid.NAMESPACE_URL, seed+"/surface"))
        (dest/"meta.json").write_text(encode(meta)+"\n", encoding="utf-8")
        for name in NATIVE:
            files[FOLDER+"/"+name] = (dest/name).read_bytes()
    verify_packet(files, arrays, selected)
    out.parent.mkdir(exist_ok=True, parents=True)
    with ZipFile(out, "x", compression=ZIP_DEFLATED) as z:
        for name, value in sorted(files.items()):
            item = ZipInfo(name, date_time=(2026, 12, 20, 0, 0, 0))
            item.external_attr = 0o100644 << 16
            z.writestr(item, value, compress_type=ZIP_DEFLATED, compresslevel=9)
    with ZipFile(out, "r") as z:
        if len(z.namelist()) != len(files) or {k: z.read(k) for k in z.namelist()} != files:
            raise ValueError("Packet verification failed")
    print(len(files), out.stat().st_size, sha256(out.read_bytes()).hexdigest())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path, required=True, help="wide_example output directory")
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    package(args.run, sample(args.run, args.cache, args.fetch), args.out)


if __name__ == "__main__":
    main()
