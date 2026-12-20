"""Recheck a traced Paris edge on five contiguous, native axial sections.

The scored station is the geometric midpoint. The corresponding edge
intersections with integer Z can be slightly displaced in X and Y. Record
both, without modifying scores. The drawings are selected diagnostics.
"""

from collections import Counter

import numpy as np

from .predict import ParisScan
from .sources import ORIGIN


def edge_crossings(edge, seg, sign, center_z=None):
    """Integer Z intersections along a single forward edge, no extrapolation."""
    p, q = edge
    if center_z is None:
        center_z = int(np.rint((p[2]+q[2])*.5))
    z = center_z + sign*np.arange(-2, 3)
    if (q[2]-p[2])*sign <= 0:
        return None
    t = (z-p[2]) / (q[2]-p[2])
    if (t < 0).any() or (t > 1).any():
        return None
    xyz = np.rint(p + t[:, None]*(q-p)).astype(int)
    local = xyz - ORIGIN
    if (local < 0).any() or (local >= seg.shape[::-1]).any():
        return None
    return xyz, seg[tuple(local[:, ::-1].T)]


def sequences(seg, refs, predictions, report, method):
    """Describe every slot in the labelled volume, including background."""
    data = []
    for key in sorted(report):
        site = refs[key]
        sign = int(np.sign(site["advance"][0][2]))
        trace = report[key][method]
        pred = predictions[key]
        for i, tag in enumerate(trace["category"]):
            if tag not in ("target", "other", "background"):
                continue
            row, col = 4+i//14, 5+2*(i%14)
            if method == "trace":
                if not pred["valid"][row:row+2, col-1:col+2].all():
                    raise ValueError("Invalid pair of fine faces")
                edge = pred["xyz"][row:row+2, col]
            else:
                edge = pred["straight_xyz"][row:row+2, col//2:col//2+2].mean(1)
            rec = dict(key=key, method=method, category=tag, target_id=site["instance"],
                       depth=row*20+10, across=col*10, id=trace["label"][i],
                       slot_xyz=np.rint(edge.mean(0)).astype(int).tolist())
            sample = edge_crossings(edge, seg, sign)
            if sample is not None:
                xyz, ids = sample
                rec.update(xyz=xyz.tolist(), labels=ids.tolist(),
                           any_other=bool(((ids > 0) & (ids != site["instance"])).any()),
                           same_five=bool((ids == rec["id"]).all()))
            data.append(rec)
    return data


def paired_candidates(seg, refs, predictions, report, straight):
    """Find a diagnostic pair in *the same* five CT sections.

    Both intersections must stay inside the corresponding accepted segment
    of the shared edge. This is a selected illustration, never a metric.
    """
    for rec in straight:
        if rec["category"] != "other" or not rec.get("same_five"):
            continue
        key = rec["key"]
        r, c = rec["depth"]//20, rec["across"]//10
        slot = (r-4)*14+(c-5)//2
        if report[key]["trace"]["category"][slot] != "target":
            continue
        edge = predictions[key]["xyz"][r:r+2, c]
        sign = int(np.sign(refs[key]["advance"][0][2]))
        crossings = edge_crossings(edge, seg, sign, rec["xyz"][2][2])
        if crossings is not None and (crossings[1] == rec["target_id"]).all():
            yield dict(**rec, trace_xyz=crossings[0].tolist(),
                       trace_labels=crossings[1].tolist(),
                       trace_slot_xyz=np.rint(edge.mean(0)).astype(int).tolist())


def load_patch(seg, rec, scan, radius=28):
    """Cover both intersections in one fixed crop without extrapolation."""
    xyz = np.asarray(rec["xyz"])
    trace = np.asarray(rec["trace_xyz"])
    points = np.vstack([xyz, trace])
    center = (points.max(0)+points.min(0))//2
    if (abs(points[:, :2]-center[:2]) > radius-3).any():
        return None
    x, y = center[:2]-radius
    span = 2*radius+1
    z = xyz[:, 2]
    absolute = np.indices((5, span, span)) + np.array([0, y, x])[:, None, None, None]
    absolute[0] = z[:, None, None]
    local = absolute - ORIGIN[::-1, None, None, None]
    if (local < 0).any() or (local >= np.array(seg.shape)[:, None, None, None]).any():
        return None
    seg_view = seg[tuple(local)]
    keys = absolute//128
    need = [tuple(k) for k in np.unique(keys.reshape(3, -1).T, axis=0)]
    if not all("/".join(map(str, k)) in scan.hashes for k in need):
        return None
    ct = np.empty_like(seg_view, dtype=np.uint8)
    for k in need:
        use = (keys == np.array(k)[:, None, None, None]).all(0)
        ct[use] = scan.block(k)[tuple(absolute[:, use] % 128)]
    for p, label in ((xyz, "labels"), (trace, "trace_labels")):
        at = np.arange(5), p[:, 1]-y, p[:, 0]-x
        if not (p[:, 2] == z).all() or seg_view[at].tolist() != rec[label]:
            raise ValueError("Display and query coordinates differ")
    return ct, seg_view, dict(xy0=[int(x), int(y)], **rec)


def draw(path, ct, masks, info):
    """Visualize native CT above the same data with annotation contours."""
    from PIL import Image, ImageDraw, ImageFont
    scale = 4
    side = scale*ct.shape[1]
    margin = 122
    width = margin+5*side+4*8+20
    canvas = Image.new("RGB", (width, 2*side+238), "#131c25")
    ink = ImageDraw.Draw(canvas)
    title = ImageFont.truetype("DejaVuSans-Bold.ttf", 25)
    bold = ImageFont.truetype("DejaVuSans-Bold.ttf", 15)
    text = ImageFont.truetype("DejaVuSans.ttf", 15)
    target, other = (81, 235, 192), (255, 155, 95)
    marker, control = (255, 239, 51), (255, 103, 205)
    name = info["key"].split("-")[-1]
    headline = "Straight extrusion and CT tracing reach different sheets"
    desc = (f'PHercParis4    /    Selected example    /    Start {name}    /    '
            f'Target ID {info["target_id"]}    /    Nominal advance {info["depth"]} voxels'
            f'    /    Lateral position {info["across"]} voxels')
    ink.text((20, 13), headline, font=title, fill="white")
    ink.text((20, 52), desc, font=text, fill="#d0dce5")
    ink.text((20, 117+side//2-10), "CT", font=bold, fill="white")
    ink.multiline_text((20, 125+side+side//2-31), "CT with\nmanual\ncontours", spacing=5,
                       font=bold, fill="white")
    lo, hi = np.percentile(ct, [1, 99])
    values = np.clip((ct.astype(float)-lo)*255/max(1., hi-lo), 0, 255).astype(np.uint8)
    for i, (x, y, z) in enumerate(info["xyz"]):
        left = margin + i*(side+8)
        label = info["labels"][i]
        ink.text((left+3, 89), f"Z {z}", font=bold, fill="white")
        ink.text((left+92, 89), f"ID {label}", font=bold, fill=control)
        label = info["trace_labels"][i]
        ink.text((left+162, 89), f"ID {label}", font=bold, fill=marker)
        base = np.repeat(np.repeat(values[i], scale, 0), scale, 1)
        rgb = np.repeat(base[..., None], 3, 2)
        mask = np.repeat(np.repeat(masks[i], scale, 0), scale, 1)
        for k, top in enumerate((117, 125+side)):
            if k:
                padded = np.pad(mask, 1, mode="edge")
                edge = ((mask != padded[:-2, 1:-1]) | (mask != padded[2:, 1:-1]) |
                        (mask != padded[1:-1, :-2]) | (mask != padded[1:-1, 2:]))
                rgb[edge & (mask == info["target_id"])] = target
                rgb[edge & (mask != info["target_id"]) & (mask > 0)] = other
            canvas.paste(Image.fromarray(rgb), (left, top))
            points = [(x, y, control), (*info["trace_xyz"][i][:2], marker)]
            for px, py, color in points:
                u = left+(px-info["xy0"][0])*scale+scale//2
                v = top+(py-info["xy0"][1])*scale+scale//2
                for du, dv in ((0, 1), (0, -1), (1, 0), (-1, 0)):
                    line = (u+4*du, v+4*dv, u+10*du, v+10*dv)
                    ink.line(line, fill="black", width=4)
                    ink.line(line, fill=color, width=2)
    foot = 2*side+144
    ink.text((margin, foot), "+  Straight extrusion", font=bold, fill=control)
    for px, color, label in ((390, marker, "+  CT trace"),
                             (630, target, "Target outline"), (890, other, "Other sheet outlines")):
        ink.text((px, foot), label, font=bold, fill=color)
    ink.text((margin, foot+31), f'Each panel spans {ct.shape[1]} × {ct.shape[1]} voxels at '
             f'7.91 µm per voxel. All panels use a common intensity window of {lo:.0f}–{hi:.0f}.',
             font=text, fill="#d0dce5")
    ink.text((margin, foot+56), "CT © EduceLab/The University of Kentucky, EduceLab-Scrolls. Vesuvius Challenge labels. Local inspection only.", font=text, fill="#b3c6d6")
    canvas.save(path)


def inspect_sections(seg, sites, predictions, cases, root, fetch):
    """Post hoc diagnostic. Never condition the main scores on this check."""
    records = {m: sequences(seg, sites, predictions, cases, m) for m in ("trace", "straight")}
    summary = {}
    for method, rows in records.items():
        summary[method] = {}
        for tag in ("target", "other", "background"):
            group = [r for r in rows if r["category"] == tag]
            full = [r for r in group if "labels" in r]
            summary[method][tag] = dict(
                slots=len(group), five_sections=len(full), same_five=sum(r["same_five"] for r in full),
                any_other=sum(r["any_other"] for r in full),
                observed_ids=dict(Counter(str(r["id"]) for r in group)))
    if root is not None:
        scan = ParisScan(root / "ct", fetch)
        for rec in paired_candidates(seg, sites, predictions, cases, records["straight"]):
            patch = load_patch(seg, rec, scan)
            if patch is not None:
                draw(root / "xy.png", *patch)
                break
        else:
            raise ValueError("No matching five-section example")
    return summary
