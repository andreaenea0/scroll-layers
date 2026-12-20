"""Independently export both objects of the published PHerc. 211 store."""
import argparse
from hashlib import sha256
from pathlib import Path
import shutil
import sqlite3
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import numpy as np

from scroll_layers._geometry import quadrilaterals
from scroll_layers.frames import merge
from scroll_layers.points import read_collections
from scroll_layers.store_cli import _execute
from scroll_layers.tifxyz import read_tifxyz
from .review_native import PACKET
from .review_pack import ACQ, FOLDER, NATIVE, ROOT

STORE = "2a211bdab2a4cf1119c354da78a0188d016b2bcccd316284fe52d48dda871fff"


def verify(binary, archive, store):
    if sha256(archive.read_bytes()).hexdigest() != PACKET or sha256(store.read_bytes()).hexdigest() != STORE:
        raise ValueError("Check published files before native export")
    exporter = (binary/"vc_object_export").resolve(strict=True)
    with TemporaryDirectory() as work:
        root = Path(work).resolve()
        db = root/"local.vcobj"
        shutil.copyfile(store, db)
        conn = sqlite3.connect(db.as_uri()+"?mode=ro&immutable=1", uri=True)
        try:
            if (conn.execute("pragma integrity_check").fetchall() != [("ok",)]
                    or conn.execute("pragma foreign_key_check").fetchall()
                    or conn.execute("select count(*) from objects").fetchone() != (2,)
                    or conn.execute("select count(*) from source_points").fetchone() != (5,)):
                raise ValueError("Invalid store structure")
        finally:
            conn.close()
        with ZipFile(archive) as source:
            for file in NATIVE:
                source.extract(FOLDER+"/"+file, root)
            source.extract("inspect.json", root)
        pts, ok, info = read_tifxyz(root/FOLDER)
        expected = read_collections(root/"inspect.json")[1]
        frame = {"volume_uuid": ACQ, "scale_factor": 1}
        for uid, name in [(info["uuid"], "mesh.tifxyz"), (expected["uuid"], "points.json")]:
            _execute(exporter, root, "--db", db.name, "--uuid", uid, "--output", name)
        p, v, meta = read_tifxyz(root/"mesh.tifxyz")
        if (not np.array_equal(p, pts) or not np.array_equal(v, ok)
                or meta["scale"] != info["scale"] or meta["uuid"] != info["uuid"]
                or merge(meta) != frame or int(v.sum()) != 15883 or int(quadrilaterals(v).sum()) != 15339):
            raise ValueError("Different native geometry, mask or frame")
        groups = read_collections(root/"points.json")
        if (set(groups) != {1} or groups[1]["uuid"] != expected["uuid"] or merge(groups[1]) != frame
                or len(groups[1]["points"]) != 5
                or {k: m["p"] for k, m in expected["points"].items()}
                != {k: m["p"] for k, m in groups[1]["points"].items()}):
            raise ValueError("Different marker coordinates or frame")
        print("Verified PHerc0211", ACQ, "scale 1", int(v.sum()), "vertices,",
              int(quadrilaterals(v).sum()), "faces and", len(groups[1]["points"]), "review points")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bin", type=Path, required=True, help="trusted build containing vc_object_export")
    parser.add_argument("--archive", type=Path, default=ROOT/"examples/PHerc0211.zip")
    parser.add_argument("--store", type=Path, default=ROOT/"examples/PHerc0211.vcobj")
    args = parser.parse_args()
    verify(args.bin, args.archive, args.store)


if __name__ == "__main__":
    main()
