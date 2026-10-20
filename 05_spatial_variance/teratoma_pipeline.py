#!/usr/bin/env python3
"""
Teratoma microbiopsy pipeline
=============================

Reliable, reproducible pipeline for the laser-capture microbiopsy / teratoma
project. Works directly from the Hamamatsu NDPI whole-slide images and their
NDP.view annotation files (``*.ndpi.ndpa``). No openslide / libvips required:
the downsampled NDPI pyramid levels are standard JPEGs and are decoded with
Pillow.

It does two things:

1.  ANNOTATED REFERENCE FIGURES (publication quality)
    For every scanned section it renders the H&E tissue (straight from the
    NDPI), draws the microbiopsy cut outlines, an EXACT scale bar and the PD
    ID. Colour / labelling / inclusion is driven by an optional annotation
    table so future rounds only need to edit a CSV (no code changes).

2.  INTER-MICROBIOPSY DISTANCES
    Polygon (area) centroid of every cut, in physical microns, and the full
    pairwise Euclidean distance matrix per section. Because distances are in
    microns they are directly comparable in magnitude across tumours. (True
    spatial distance is only defined *within* a physical section; cuts on
    different sections live in different coordinate frames.)

Coordinate maths (validated against the imagery)
------------------------------------------------
* Full-resolution pixel size:  nm_per_px0 = 1e7 / XResolution(px per cm).
* A pyramid level L has downsample  ds = width0 / widthL  and pixel size
  nm_per_px_L = nm_per_px0 * ds.
* NDPA point coordinates are absolute slide positions in nm, origin = slide
  centre. The level-0 image is centred on (XOffsetFromCentre, YOffsetFromCentre)
  (NDPI tags 65422 / 65423), so the image top-left in slide-nm is
  (xoff - width0*nm_per_px0/2,  yoff - height0*nm_per_px0/2).
  pixel = (point_nm - topleft_nm) / nm_per_px_L.

Author: Joseph Christophe
"""

import os
import io
import csv
import glob
import math
import struct
import xml.etree.ElementTree as ET

import numpy as np
from PIL import Image

Image.MAX_IMAGE_PIXELS = None  # these are large WSIs

# --------------------------------------------------------------------------- #
#  NDPI reading
# --------------------------------------------------------------------------- #

# TIFF type -> byte size
_TYPESIZE = {1: 1, 2: 1, 3: 2, 4: 4, 5: 8, 6: 1, 7: 1, 8: 2, 9: 4, 10: 8, 11: 4, 12: 8}


def _read_ifds(f):
    """Return (byteorder, [ifd_dict, ...]) reading every IFD's tags lazily."""
    f.seek(0)
    hdr = f.read(8)
    bo = "<" if hdr[:2] == b"II" else ">"
    off = struct.unpack(bo + "I", hdr[4:8])[0]
    ifds, seen = [], set()
    while off and off not in seen and len(ifds) < 200:
        seen.add(off)
        f.seek(off)
        n = struct.unpack(bo + "H", f.read(2))[0]
        ent = f.read(n * 12)
        d = {}
        for i in range(n):
            tag, typ, cnt = struct.unpack(bo + "HHI", ent[i * 12:i * 12 + 8])
            raw4 = ent[i * 12 + 8:i * 12 + 12]
            size = _TYPESIZE.get(typ, 1) * cnt
            if size <= 4:
                raw = raw4
            else:
                ptr = struct.unpack(bo + "I", raw4)[0]
                cur = f.tell()
                f.seek(ptr)
                raw = f.read(size)
                f.seek(cur)
            if typ == 3:
                v = struct.unpack(bo + "H", raw[:2])[0]
            elif typ == 4:
                v = struct.unpack(bo + "I", raw[:4])[0]
            elif typ == 5:
                num, den = struct.unpack(bo + "II", raw[:8])
                v = (num / den) if den else None
            elif typ == 2:
                v = raw.split(b"\x00")[0].decode("latin1", "replace")
            else:
                v = raw
            d[tag] = v
        off = struct.unpack(bo + "I", f.read(4))[0]
        ifds.append(d)
    return bo, ifds


class NDPI:
    """Lightweight reader for NDPI metadata + decodable pyramid levels."""

    def __init__(self, path):
        self.path = path
        self.f = open(path, "rb")
        self.bo, self.ifds = _read_ifds(self.f)
        L0 = self.ifds[0]
        self.width0 = L0[256]
        self.height0 = L0[257]
        xres = L0.get(282)  # pixels per cm (ResolutionUnit == 3)
        self.nm_per_px0 = 1e7 / xres            # 1 cm = 1e7 nm
        self.um_per_px0 = self.nm_per_px0 / 1e3
        self.mag = struct.unpack("<f", L0[65421])[0] if isinstance(L0.get(65421), bytes) else None
        self.xoff = struct.unpack("<i", L0[65422])[0]   # nm, slide-centre origin
        self.yoff = struct.unpack("<i", L0[65423])[0]
        self.reference = L0.get(65427, "")
        # slide-nm position of the level-0 image top-left corner
        self.x_nm_min = self.xoff - self.width0 * self.nm_per_px0 / 2.0
        self.y_nm_min = self.yoff - self.height0 * self.nm_per_px0 / 2.0
        self.base_aspect = self.width0 / self.height0

    # -- pyramid handling --------------------------------------------------- #
    def tissue_levels(self):
        """IFD indices that are tissue pyramid levels (exclude macro/map)."""
        out = []
        for i, d in enumerate(self.ifds):
            w, h, comp = d.get(256), d.get(257), d.get(259)
            if not (w and h and comp == 7):
                continue
            if abs((w / h) - self.base_aspect) / self.base_aspect < 0.05:
                out.append((i, w, h))
        return out

    def pick_level(self, target_width=3500):
        """Smallest tissue level with width >= target_width (else the largest)."""
        levels = self.tissue_levels()
        big = [t for t in levels if t[1] >= target_width]
        return min(big, key=lambda t: t[1]) if big else max(levels, key=lambda t: t[1])

    def read_level(self, ifd_index):
        d = self.ifds[ifd_index]
        self.f.seek(d[273])                      # StripOffsets
        data = self.f.read(d[279])               # StripByteCounts
        return Image.open(io.BytesIO(data)).convert("RGB")

    def close(self):
        try:
            self.f.close()
        except Exception:
            pass


# --------------------------------------------------------------------------- #
#  NDPA (annotation) reading + geometry
# --------------------------------------------------------------------------- #

def polygon_centroid(pts):
    """Area centroid of a polygon; falls back to vertex mean if degenerate."""
    n = len(pts)
    if n == 1:
        return pts[0]
    A = cx = cy = 0.0
    for i in range(n):
        x0, y0 = pts[i]
        x1, y1 = pts[(i + 1) % n]
        cross = x0 * y1 - x1 * y0
        A += cross
        cx += (x0 + x1) * cross
        cy += (y0 + y1) * cross
    A *= 0.5
    if abs(A) < 1e-9:
        xs = [p[0] for p in pts]
        ys = [p[1] for p in pts]
        return (sum(xs) / n, sum(ys) / n)
    return (cx / (6 * A), cy / (6 * A))


def _point_in_polygon(p, poly):
    """Ray-casting point-in-polygon test."""
    x, y = p
    inside = False
    n = len(poly)
    j = n - 1
    for i in range(n):
        xi, yi = poly[i]
        xj, yj = poly[j]
        if ((yi > y) != (yj > y)) and (x < (xj - xi) * (y - yi) / (yj - yi + 1e-12) + xi):
            inside = not inside
        j = i
    return inside


def _nearest_on_polygon(p, poly):
    """Closest point on a polygon's boundary to point `p` (project onto each edge)."""
    px, py = p
    best = None
    n = len(poly)
    for i in range(n):
        ax_, ay_ = poly[i]
        bx, by = poly[(i + 1) % n]
        dx, dy = bx - ax_, by - ay_
        L2 = dx * dx + dy * dy
        t = 0.0 if L2 == 0 else max(0.0, min(1.0, ((px - ax_) * dx + (py - ay_) * dy) / L2))
        qx, qy = ax_ + t * dx, ay_ + t * dy
        d = (qx - px) ** 2 + (qy - py) ** 2
        if best is None or d < best[0]:
            best = (d, (qx, qy))
    return best[1]


def representative_centroid(poly):
    """Area centroid, pulled onto the outline if it falls outside the shape.

    For concave / crescent-shaped cuts the area centroid can land in the empty
    concavity (outside the annotated tissue). We keep the area centroid when it
    is inside the outline, otherwise snap it to the nearest point on the boundary
    so the marker sits on the annotated area and the distance it represents is a
    real tissue location.
    """
    c = polygon_centroid(poly)
    return c if _point_in_polygon(c, poly) else _nearest_on_polygon(c, poly)


def parse_ndpa(path):
    """Return list of cut dicts: sample, short, kind, points_nm, centroid_nm, radius_nm."""
    root = ET.parse(path).getroot()
    cuts = []
    for st in root.findall("ndpviewstate"):
        title = (st.findtext("title") or "").strip()
        ann = st.find("annotation")
        if ann is None:
            continue
        kind = ann.get("type")
        radius_nm = None
        if kind == "freehand":
            pl = ann.find("pointlist")
            pts = [(int(p.findtext("x")), int(p.findtext("y"))) for p in pl.findall("point")]
            if not pts:
                continue
            cen = representative_centroid(pts)     # area centroid, snapped onto the outline if outside
        elif kind == "circle":
            cx, cy = int(ann.findtext("x")), int(ann.findtext("y"))
            radius_nm = int(ann.findtext("radius"))
            cen = (cx, cy)
            # approximate the circle as a 64-gon for drawing
            pts = [(cx + radius_nm * math.cos(t), cy + radius_nm * math.sin(t))
                   for t in np.linspace(0, 2 * math.pi, 64, endpoint=False)]
        else:
            continue
        short = title.split("_")[-1] if "_" in title else title
        cuts.append(dict(sample=title, short=short, kind=kind,
                         points_nm=pts, centroid_nm=cen, radius_nm=radius_nm))
    return cuts


# --------------------------------------------------------------------------- #
#  Annotation table (the flexible hook for future rounds)
# --------------------------------------------------------------------------- #

DEFAULT_PALETTE = [
    "#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F", "#8491B4",
    "#91D1C2", "#DC0000", "#7E6148", "#B09C85", "#FDB462", "#B3DE69",
]


def load_annotations(path):
    """
    Optional CSV keyed by `sample` (e.g. PD48838a_lo0002). Recognised columns
    (all optional): include (1/0/yes/no), group, color (#hex or name), label.
    Returns {} if the file does not exist, so the pipeline runs with defaults.
    """
    if not path or not os.path.exists(path):
        return {}
    out = {}
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            key = (row.get("sample") or "").strip()
            if not key:
                continue
            rec = {}
            if "include" in row and str(row["include"]).strip() != "":
                rec["include"] = str(row["include"]).strip().lower() not in ("0", "no", "false", "drop", "exclude")
            for k in ("group", "color", "label"):
                if k in row and str(row[k]).strip() != "":
                    rec[k] = str(row[k]).strip()
            out[key] = rec
    return out


def resolve_style(cuts, annot, default_color="#E64B35"):
    """Attach include/color/label/group to each cut from the annotation table."""
    # deterministic palette for groups that have no explicit colour
    groups = []
    for c in cuts:
        g = annot.get(c["sample"], {}).get("group")
        if g and g not in groups:
            groups.append(g)
    palette = {g: DEFAULT_PALETTE[i % len(DEFAULT_PALETTE)] for i, g in enumerate(groups)}
    for c in cuts:
        a = annot.get(c["sample"], {})
        c["include"] = a.get("include", True)
        c["group"] = a.get("group", "")
        c["label"] = a.get("label", c["short"])
        c["color"] = a.get("color") or (palette.get(c["group"]) if c["group"] else default_color)
    # legend reflects the ACTUAL colours used (explicit colours included)
    group_color = {}
    for c in cuts:
        if c["group"] and c.get("include", True):
            group_color.setdefault(c["group"], c["color"])
    return cuts, group_color


# --------------------------------------------------------------------------- #
#  Figure rendering
# --------------------------------------------------------------------------- #

def _nice_bar(width_um):
    """A 'nice' scale-bar length (~1/6 of image width) in microns."""
    target = width_um / 6.0
    nice = [50, 100, 200, 250, 500, 1000, 2000, 2500, 5000, 10000]
    return min(nice, key=lambda v: abs(v - target))


def _runs_1d(mask, gap):
    """Contiguous True runs in a 1-D boolean array, merging gaps <= `gap`."""
    idx = np.where(mask)[0]
    if len(idx) == 0:
        return []
    runs, s, p = [], idx[0], idx[0]
    for i in idx[1:]:
        if i - p <= gap:
            p = i
        else:
            runs.append((s, p)); s = p = i
    runs.append((s, p))
    return runs


def _select_run(mask, a, b, gap):
    """The run (merged across small gaps) overlapping [a, b]; else nearest."""
    runs = _runs_1d(mask, gap)
    if not runs:
        return None
    cand = [r for r in runs if r[1] >= a and r[0] <= b]
    if not cand:
        mid = 0.5 * (a + b)
        cand = [min(runs, key=lambda r: min(abs(r[0] - mid), abs(r[1] - mid)))]
    return min(r[0] for r in cand), max(r[1] for r in cand)


def _crop_window_um(bg, drawn, to_img_um, umpp, pad_mm):
    """Bounding box (x0,x1,y0,y1 in image-µm) of the tissue piece holding the cuts.

    Tissue (non-white) is projected onto x and y; the run that overlaps the cut
    span is selected, isolating the annotated piece and dropping empty pieces.
    """
    H, W = bg.shape[:2]
    pts = [(to_img_um(xn, yn)[0] / umpp, to_img_um(xn, yn)[1] / umpp)
           for c in drawn for (xn, yn) in c["points_nm"]]
    xs = [p[0] for p in pts]
    ys = [p[1] for p in pts]
    cx0, cx1, cy0, cy1 = min(xs), max(xs), min(ys), max(ys)

    # tissue = actually stained (coloured) pixels, NOT merely non-white. This
    # ignores grey scanner streaks / dust in the gap between pieces, which would
    # otherwise bridge two pieces into one run.
    if bg.ndim == 3:
        rgb = bg.astype(np.float32)
        mx = rgb.max(2); mn = rgb.min(2)
        sat = (mx - mn) / (mx + 1e-6)
        tissue = (mx < 245) & (sat > 0.12)
    else:
        tissue = bg < 220
    rx = _select_run(tissue.sum(0) > 0.02 * H, cx0, cx1, int(0.03 * W)) or (cx0, cx1)
    x0, x1 = rx
    band = tissue[:, max(0, int(x0)):max(1, int(x1))]
    ry = _select_run(band.sum(1) > 0.02 * band.shape[1], cy0, cy1, int(0.03 * H)) or (cy0, cy1)
    y0, y1 = ry

    x0, x1 = min(x0, cx0), max(x1, cx1)              # always include every cut
    y0, y1 = min(y0, cy0), max(y1, cy1)
    pad = pad_mm * 1000.0 / umpp
    x0, x1 = max(0, x0 - pad), min(W, x1 + pad)
    y0, y1 = max(0, y0 - pad), min(H, y1 + pad)
    return x0 * umpp, x1 * umpp, y0 * umpp, y1 * umpp


def render_figure(ndpi, cuts, group_color, pd_id, outstem,
                  target_width=3500, formats=("png", "pdf", "svg"),
                  show_labels=True, scalebar_um=None, dpi=350, max_bg_px=3000,
                  crop_to_cuts=True, crop_pad_mm=0.9,
                  line_width=4.0, dot_size=5.5, label_size=20.0, pd_size=28,
                  fill_cuts=False, fill_alpha=0.55, label_color=None, label_overrides=None):
    """Render one section figure to <outstem>.<ext> for each requested format.

    max_bg_px caps the background's longest side (downsampled before drawing).
    This bounds render time / file size; it does NOT affect alignment or the
    scale bar, which are computed in physical microns, not pixels.

    crop_to_cuts crops the field of view to the tissue piece that contains the
    drawn cuts (so empty / unannotated pieces are dropped). The scale bar is
    re-sized to, and remains exact for, the cropped field of view.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Polygon as MPoly, Rectangle
    from matplotlib.lines import Line2D

    idx, W, H = ndpi.pick_level(target_width)
    img = ndpi.read_level(idx)
    if max(img.size) > max_bg_px:                    # downsample for speed
        s = max_bg_px / max(img.size)
        img = img.resize((max(1, round(img.size[0] * s)), max(1, round(img.size[1] * s))), Image.BILINEAR)
    bg = np.asarray(img)
    bw, bh = img.size
    umpp = ndpi.um_per_px0 * (ndpi.width0 / bw)     # microns per pixel at this (display) level

    # image extent in microns (top-left origin, y increasing downward)
    W_um, H_um = bw * umpp, bh * umpp

    def to_img_um(xn, yn):
        return ((xn - ndpi.x_nm_min) / 1e3, (yn - ndpi.y_nm_min) / 1e3)

    drawn = [c for c in cuts if c.get("include", True)]

    # crop the field of view to the tissue piece holding the cuts (drop empties)
    if crop_to_cuts and drawn:
        x0u, x1u, y0u, y1u = _crop_window_um(bg, drawn, to_img_um, umpp, crop_pad_mm)
    else:
        x0u, x1u, y0u, y1u = 0.0, W_um, 0.0, H_um
    Wc, Hc = (x1u - x0u), (y1u - y0u)

    fig_w_in = 12.0
    fig, ax = plt.subplots(figsize=(fig_w_in, max(1.0, fig_w_in * (Hc / Wc))))
    ax.imshow(bg, extent=[0, W_um, H_um, 0], interpolation="bilinear", zorder=0)

    # outlines + centroid markers first, collecting the labels (and outlines) to place
    label_items = []
    for c in drawn:
        poly_um = [to_img_um(x, y) for x, y in c["points_nm"]]
        ax.add_patch(MPoly(poly_um, closed=True, fill=fill_cuts,
                           facecolor=(c["color"] if fill_cuts else "none"),
                           alpha=(fill_alpha if fill_cuts else 1.0),
                           edgecolor=c["color"], linewidth=line_width, zorder=3))
        cx, cy = to_img_um(*c["centroid_nm"])
        ax.plot(cx, cy, "o", ms=dot_size, color=c["color"], zorder=4)
        label_items.append((cx, cy, c["label"], c["color"], poly_um))

    # place labels; crowded ones get a leader line to the NEAREST OUTLINE EDGE,
    # isolated ones just sit beside their cut with no line.
    if show_labels and label_items:
        mu_per_pt = Wc / (fig_w_in * 72.0)
        obstacles = []                                          # cut-outline bounding boxes to avoid covering
        for (_cx, _cy, _t, _c, poly) in label_items:
            xs = [p[0] for p in poly]; ys = [p[1] for p in poly]
            obstacles.append((min(xs), max(xs), min(ys), max(ys)))
        anchors, _leaders = _layout_labels([(x, y, t) for (x, y, t, _c, _p) in label_items],
                                           mu_per_pt, (x0u, x1u, y0u, y1u), label_size, dot_size,
                                           obstacles, label_overrides)
        for (cx, cy, text, col, poly), (ax_x, ay) in zip(label_items, anchors):
            lcol = label_color or col                           # label text colour (marker keeps `col`)
            # leader line from the cut centroid to the label (always drawn), so labels can
            # be moved into clear space without losing the cut <-> label association
            ax.annotate(text, xy=(cx, cy), xytext=(ax_x, ay), ha="center", va="center",
                        fontsize=label_size, fontweight="bold", color=lcol, zorder=5,
                        path_effects=_halo(3),
                        arrowprops=dict(arrowstyle="-", color=col,
                                        linewidth=max(2.2, line_width * 0.85),
                                        shrinkA=label_size * 0.22, shrinkB=max(1.5, dot_size * 0.5)))

    # scale bar (exact), sized to the cropped field of view
    bar = scalebar_um or _nice_bar(Wc)
    bx1, by1 = x1u - 0.03 * Wc, y1u - 0.03 * Hc
    bx0 = bx1 - bar
    bar_h = 0.012 * Hc
    ax.add_patch(Rectangle((bx0, by1 - bar_h), bar, bar_h, color="black", zorder=6))
    ax.text((bx0 + bx1) / 2, by1 - bar_h - 0.012 * Hc,
            _fmt_len(bar), ha="center", va="bottom", fontsize=22, fontweight="bold", zorder=6)

    # PD ID (large, high-contrast, top-left) -- skipped when pd_id is empty/None
    if pd_id:
        ax.text(0.012, 0.985, pd_id, transform=ax.transAxes, ha="left", va="top",
                fontsize=pd_size, fontweight="bold", color="black", zorder=6, path_effects=_halo(5))

    # legend for groups (only if groups are in use)
    if group_color:
        handles = [Line2D([0], [0], marker="o", color="w", markerfacecolor=col,
                          markersize=14, label=g) for g, col in group_color.items()]
        ax.legend(handles=handles, loc="lower left", fontsize=19, frameon=True,
                  title="Cut type", title_fontsize=19)

    ax.set_xlim(x0u, x1u)
    ax.set_ylim(y1u, y0u)
    ax.set_axis_off()
    fig.subplots_adjust(left=0, right=1, top=1, bottom=0)

    paths = []
    for ext in formats:
        p = f"{outstem}.{ext}"
        fig.savefig(p, dpi=dpi, bbox_inches="tight", pad_inches=0.02)
        paths.append(p)
    plt.close(fig)
    return paths, dict(level_index=idx, level_w=bw, level_h=bh, um_per_px=umpp,
                       scalebar_um=bar, n_drawn=len(drawn),
                       crop_um=(round(Wc), round(Hc)))


def _halo(lw=2):
    import matplotlib.patheffects as pe
    return [pe.withStroke(linewidth=lw, foreground="white")]


def _fmt_len(um):
    return f"{um/1000:.0f} mm" if um >= 1000 and um % 1000 == 0 else (
        f"{um/1000:g} mm" if um >= 1000 else f"{um:g} µm")


def _rect_overlap(a, b):
    """Overlap area of two axis-aligned boxes (x0, x1, y0, y1)."""
    ox = max(0.0, min(a[1], b[1]) - max(a[0], b[0]))
    oy = max(0.0, min(a[3], b[3]) - max(a[2], b[2]))
    return ox * oy


# candidate label directions (unit vectors): E, SE, NE, W, SW, NW, S, N
_LABEL_DIRS = [(1, 0), (0.71, 0.71), (0.71, -0.71), (-1, 0),
               (-0.71, 0.71), (-0.71, -0.71), (0, 1), (0, -1)]


def _seg_cross(a, b, c, d):
    """True if segment a-b properly crosses segment c-d."""
    def ccw(p, q, r):
        return (r[1] - p[1]) * (q[0] - p[0]) > (q[1] - p[1]) * (r[0] - p[0])
    return (ccw(a, c, d) != ccw(b, c, d)) and (ccw(a, b, c) != ccw(a, b, d))


def _layout_labels(items, mu_per_pt, crop, label_size, dot_size, obstacles=None, label_overrides=None):
    """Place microbiopsy labels to minimise overlaps (other labels, cut markers,
    cut outlines), keep each label close to its own cut, and avoid leader-line
    crossings. A greedy pass (most-crowded cut first) is followed by several
    relaxation passes in which each label re-optimises against the CURRENT
    positions of all the others. Every label gets a leader line (drawn by the
    caller from the cut centroid), so labels can move into open space freely.

    `items` = list of (cx, cy, text); `obstacles` = optional (x0,x1,y0,y1) outline
    bounding boxes. Returns ``(anchors, leaders)`` -- an ``(x, y)`` per item and a
    leader flag (always True).
    """
    import math
    x0, x1, y0, y1 = crop
    n = len(items)
    if n == 0:
        return [], []
    cen = [(cx, cy) for cx, cy, _ in items]
    dot_r = max(dot_size, 1.0) * mu_per_pt * 1.3
    dots = [(cx - dot_r, cx + dot_r, cy - dot_r, cy + dot_r) for cx, cy in cen]
    obstacles = obstacles or []
    wh = [(0.62 * label_size * max(1, len(t)) * mu_per_pt, 1.35 * label_size * mu_per_pt)
          for _cx, _cy, t in items]
    bases = [0.5 * max(w, h) + 1.1 * h for (w, h) in wh]
    area = sum(w * h for w, h in wh) / n
    dirs = [(math.cos(a), math.sin(a)) for a in (i * math.pi / 12 for i in range(24))]
    anchors = list(cen)

    def box_of(i, ax, ay):
        w, h = wh[i]
        return (ax - w / 2, ax + w / 2, ay - h / 2, ay + h / 2)

    def penalty(i, ax, ay, consider):
        w, h = wh[i]; box = box_of(i, ax, ay)
        lab_ovs = [_rect_overlap(box, box_of(k, *anchors[k])) for k in consider]
        pen  = 8.0 * sum(lab_ovs)                                            # label overlap area
        pen += 45.0 * area * sum(1 for o in lab_ovs if o > 0.01 * area)      # hard per-label-overlap cost
        pen += 5.0 * sum(_rect_overlap(box, d) for d in dots)               # cut markers
        pen += 1.5 * sum(_rect_overlap(box, ob) for ob in obstacles)        # cut outlines
        out = (max(0, x0 - box[0]) + max(0, box[1] - x1) +
               max(0, y0 - box[2]) + max(0, box[3] - y1))
        pen += 12.0 * out * h                                               # off-canvas
        pen += 0.16 * math.hypot(ax - cen[i][0], ay - cen[i][1]) * h        # stay close
        pen += 2.5 * area * sum(1 for k in consider
                                if _seg_cross(cen[i], (ax, ay), cen[k], anchors[k]))  # leader crossings
        return pen

    def best_pos(i, consider):
        best = None
        for step in range(8):
            dist = bases[i] + step * 0.9 * max(wh[i])
            for dx, dy in dirs:
                ax, ay = cen[i][0] + dx * dist, cen[i][1] + dy * dist
                p = penalty(i, ax, ay, consider)
                if best is None or p < best[0]:
                    best = (p, ax, ay)
        return best[1], best[2]

    # fixed manual placements: {label text: (dx, dy[, dist_factor])}; screen up = -y
    overrides = label_overrides or {}
    fixed = set()
    for i in range(n):
        ov = overrides.get(items[i][2])
        if ov is not None:
            dist = bases[i] * (ov[2] if len(ov) > 2 else 1.5)
            anchors[i] = (cen[i][0] + ov[0] * dist, cen[i][1] + ov[1] * dist)
            fixed.add(i)

    free = [i for i in range(n) if i not in fixed]
    order = sorted(free, key=lambda i: min(
        (math.hypot(cen[i][0] - cen[j][0], cen[i][1] - cen[j][1]) for j in range(n) if j != i),
        default=1e18))

    placed = list(fixed)                            # manual labels are fixed obstacles
    for i in order:                                 # greedy vs already-placed labels
        anchors[i] = best_pos(i, placed)
        placed.append(i)
    for _ in range(6):                              # relaxation vs the other free labels
        for i in order:
            anchors[i] = best_pos(i, [k for k in range(n) if k != i])
    return anchors, [True] * n


# --------------------------------------------------------------------------- #
#  Distances
# --------------------------------------------------------------------------- #

def centroids_um(cuts):
    """List of (sample, x_um, y_um) in absolute slide microns (QC-included only)."""
    return [(c["sample"], c["centroid_nm"][0] / 1e3, c["centroid_nm"][1] / 1e3)
            for c in cuts if c.get("include", True)]


def pairwise_matrix(cent):
    names = [c[0] for c in cent]
    pts = np.array([[c[1], c[2]] for c in cent], dtype=float)
    if len(pts) == 0:
        return names, np.zeros((0, 0))
    d = np.sqrt(((pts[:, None, :] - pts[None, :, :]) ** 2).sum(-1))
    return names, d
