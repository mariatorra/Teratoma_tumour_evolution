#!/usr/bin/env python3
# =============================================================================
# histology_stacks.py
# -----------------------------------------------------------------------------
# Two horizontal histology stacks for PD48838 / IT_index (main-figure panel):
#   row 1  primary biopsies (biopsy01-05)   row 2  relapse biopsies (biopsy06-08)
# Only the DNA cuts that are TIPS in the PD48838 phylogeny are drawn, with FILLED
# markers and larger labels. Cut labels use the manuscript numbering (cut<N>,
# taken from the lo id: lo0028 -> cut28). Within a row, every image is scaled to
# the SAME HEIGHT (variable width) and butted together with no gaps. Each row is
# book-ended on the left by a coloured bar carrying a vertical label.
#
# Run:  python3 histology_stacks.py
#       python3 histology_stacks.py --row-h-px 1300 --bar-px 95 --label-size 50
# =============================================================================
import os, re, sys, glob, csv
import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["font.family"] = "Arial"   # Arial for the baked-in cut labels (falls back if unavailable)
import matplotlib.font_manager as fm
from PIL import Image, ImageDraw, ImageFont
# build_supp_figure is in this folder; teratoma_pipeline is in the sibling 05_spatial_variance/
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "05_spatial_variance"))
import build_supp_figure as bsf
import teratoma_pipeline as tp

args = sys.argv[1:]
def opt(f, d): return type(d)(args[args.index(f) + 1]) if f in args else d
DONOR      = "PD48838"
LABEL_SIZE = opt("--label-size", 66.0)   # microbiopsy-ID (C##) font on the histology render
DOT, LW    = 11.0, 7.0
ROW_H_PX   = opt("--row-h-px", 1250)      # common image height per row (px)
BAR_PX     = opt("--bar-px", 140)         # width of the left label bar (px)
BAR_FONT   = opt("--bar-font", 66)        # vertical bar-label font size (px)
BAR_COL    = (58, 58, 58)                 # label-bar colour (neutral dark grey)
OUTDIR     = "figures_output"            # Figure 2 histology stacks written here
os.makedirs(OUTDIR, exist_ok=True)
RCACHE     = os.path.join(OUTDIR, "_montage_cache"); os.makedirs(RCACHE, exist_ok=True)

PRIMARY = ["PD48838a", "PD48838c", "PD48838d", "PD48838e", "PD48838f"]   # biopsy01-05
RELAPSE = ["PD48838g", "PD48838h", "PD48838i"]                           # biopsy06-08

# ---- DNA cuts that are tips in the PD48838 phylogeny -------------------------
TREE = os.path.join(bsf.TREEDIR, DONOR, f"{DONOR}_snv_tree_with_branch_length.tree")
TIPS = set(re.findall(r"PD48838[a-z]_lo\d+", open(TREE).read())) - set(bsf.DROP_TIPS)
print(f"phylogeny DNA tips: {len(TIPS)}")

# per-cut histology colour (matches the tree tips) + manuscript cut name (biopsy_cut_id)
JOE_CSV = "path/to/histology_cut_info.csv"   # INPUT: per-cut histology colour + name table
JOE = {r["sample_id"]: (r["biopsy_cut_id"], r["histology_colour"])
       for r in csv.DictReader(open(JOE_CSV))}
print(f"histology-annotated cuts: {len(JOE)}")

annot = tp.load_annotations(bsf.ANNOT); over = bsf.load_overrides()

def slide_ndpas(biopsy):
    hits = glob.glob(os.path.join(bsf.SEQDIR, "**", f"{biopsy}_Slide1.ndpi.ndpa"), recursive=True)
    hits = [h for h in hits if os.path.exists(h[:-5])]
    hits.sort(key=lambda p: ("PD48838_figure2" not in p, len(p)))   # curated figure file first
    return hits

def ndpa_for(biopsy):
    h = slide_ndpas(biopsy)
    return h[0] if h else None

CUT_BLUE = bsf.GROUP_COLORS["DNA"]           # single colour for every cut annotation
HS_TW, HS_DPI = 1100, 120                    # panel-2b render resolution (independent of the supplementary)

# Manual label placements: the clock direction the leader should point from the cut.
# Applied on top of the automatic layout, so only these specific labels are moved.
_CLK = {12: (0.0, -1.0), 1: (0.5, -0.866), 2: (0.866, -0.5), 3: (1.0, 0.0),
        4: (0.866, 0.5), 5: (0.5, 0.866), 6: (0.0, 1.0), 7: (-0.5, 0.866),
        8: (-0.866, 0.5), 9: (-1.0, 0.0), 10: (-0.866, -0.5), 11: (-0.5, -0.866)}
LABEL_OVERRIDES = {   # (dx, dy[, distance_factor]); distance_factor < 1.5 shortens the leader
    "PD48838a": {"C28": _CLK[12]},                                      # B01-C28 -> 12 o'clock
    "PD48838c": {"C5": (-1.00, 0.00, 1.00), "C31": (-0.90, -0.40, 1.1)},  # B02: C5 left (closer), C31 left
    "PD48838e": {                                                       # B04:
        "C43": (0.87,  0.50, 0.70),    # 4 o'clock, short
        "C42": (0.92, -0.30, 1.10),    # ~2-3 o'clock (slightly down)
        "C33": (-0.92, -0.30, 1.10),   # ~9-10 o'clock (slightly down)
        "C32": (-1.00,  0.00, 1.15),   # 9 o'clock
        "C34": (-0.87,  0.50, 0.70),   # 8 o'clock, short
        "C20": (0.70,  0.70, 0.95),    # down-right
        "C19": (1.00,  0.00, 1.00),    # 3 o'clock
        "C29": (0.87,  0.50, 1.00),    # 4 o'clock
    },
    "PD48838g": {"C35": _CLK[9], "C45": _CLK[6], "C23": (0.25, -0.95, 0.85),  # C23 up (slightly left)
                 "C38": _CLK[3]},                                      # B06: C35 left, C45 down, C38 right
}

def render_biopsy(biopsy, label_size, stem_suffix=""):
    hits = slide_ndpas(biopsy)
    if not hits:
        print("  MISSING slide for", biopsy); return None
    ndpa = hits[0]                                   # curated figure slide (image + primary outlines)
    # Tree-tip cuts: take outlines from the curated figure file first, then SUPPLEMENT any
    # tree tip it is missing from the full annotation file(s) of the SAME slide (verified
    # identical coordinate frame), so no sequenced microbiopsy is dropped from the figure.
    seen = {}
    for c in bsf.load_cuts(ndpa, annot, over):
        if c["sample"] in TIPS:
            seen[c["sample"]] = c
    n_primary = len(seen)
    for f in hits[1:]:
        for c in bsf.load_cuts(f, annot, over):
            if c["sample"] in TIPS and c["sample"] not in seen:
                seen[c["sample"]] = c
    cuts = list(seen.values())
    if len(cuts) > n_primary:
        print(f"  {biopsy}: supplemented {len(cuts) - n_primary} cut(s) missing from the curated figure file")
    if not cuts:
        print("  no tree-tip cuts for", biopsy); return None
    for c in cuts:
        info = JOE.get(c["sample"])
        if info:
            cut = info[0].split("-")[-1]                                # e.g. "C02"
            mm = re.match(r"C0*(\d+)$", cut)
            c["label"] = ("C" + mm.group(1)) if mm else cut            # "C02" -> "C2", to match the tree
            c["color"] = info[1]
        else:
            m = re.search(r"_lo0*(\d+)", c["sample"])
            c["label"] = "C" + m.group(1) if m else c["sample"]; c["color"] = CUT_BLUE
    pc = bsf.dedupe_same_id(max(bsf.cluster_pieces(cuts, bsf.GAP_UM), key=len))
    ndpi = tp.NDPI(ndpa[:-5])
    paths, _ = tp.render_figure(ndpi, pc, {}, "", os.path.join(RCACHE, biopsy + stem_suffix),
                                target_width=HS_TW, formats=("png",),
                                dpi=HS_DPI, max_bg_px=1300,
                                label_size=label_size, dot_size=DOT, line_width=LW,
                                fill_cuts=True, label_color="#222222",
                                label_overrides=LABEL_OVERRIDES.get(biopsy))
    ndpi.close()
    return paths[0]

# Every image is scaled to a common height for the strip, which also scales its
# baked-in label text. To make the on-page cut text the SAME size across images,
# render twice: (1) at a base size to measure each image's native height, then
# (2) re-render each at label_size scaled by (its height / the reference height),
# so after the common-height resize all labels land at the reference size.
ALLB = PRIMARY + RELAPSE
VONLY = "--vertical-only" in args            # render only pass 1 + the vertical figure (panel 2b)
REF  = "PD48838c"                            # biopsy02 = 4th from the right in the primary row
if "--reuse" in args:                        # skip re-rendering; reuse cache (label/layout-only changes)
    imgs_v = {b: Image.open(os.path.join(RCACHE, b + "_v.png")).convert("RGBA")
              for b in ALLB if os.path.exists(os.path.join(RCACHE, b + "_v.png"))}
    imgs   = {b: Image.open(os.path.join(RCACHE, b + ".png")).convert("RGBA")
              for b in ALLB if os.path.exists(os.path.join(RCACHE, b + ".png"))}
    print(f"  [reuse] loaded {len(imgs_v)} cached renders (no NDPI re-render)")
else:
    h0 = {}; imgs_v = {}                     # imgs_v: constant-label renders (for the vertical layout)
    for bp in ALLB:                          # pass 1: measure + keep constant-label image
        p = render_biopsy(bp, LABEL_SIZE, "_v")
        if p:
            im = Image.open(p).convert("RGBA"); h0[bp] = im.height; imgs_v[bp] = im
        print(f"  [pass1] {bp} ({bsf.paper_label(bp)}) h={h0.get(bp)}")
    imgs = {}                                # imgs: height-matched renders (for the horizontal layout)
    for bp in (ALLB if not VONLY else []):   # pass 2: re-render at matched size (skipped for vertical-only)
        if bp not in h0: continue
        ls = max(22.0, min(90.0, LABEL_SIZE * h0[bp] / h0[REF]))
        p = render_biopsy(bp, ls)
        imgs[bp] = Image.open(p).convert("RGBA")
        print(f"  [pass2] {bp} ({bsf.paper_label(bp)}) label_size={ls:.1f}")

# ---- helpers: scale-to-height strip + vertical label bar --------------------
def to_height(im, h):
    w = max(1, round(im.width * h / im.height))
    return im.resize((w, h), Image.LANCZOS)

_FONT = fm.findfont(fm.FontProperties(family="Arial", weight="bold"))   # Arial if present, else fallback
def vbar(text, h, w=BAR_PX, fontsize=BAR_FONT):
    font = ImageFont.truetype(_FONT, fontsize)
    tmp = Image.new("RGBA", (h, w), (0, 0, 0, 0))          # horizontal, then rotate
    d = ImageDraw.Draw(tmp)
    l, t, r, b = d.textbbox((0, 0), text, font=font)
    d.text(((h - (r - l)) / 2 - l, (w - (b - t)) / 2 - t), text, fill=(255, 255, 255, 255), font=font)
    tmp = tmp.rotate(90, expand=True)                       # reads bottom -> top
    bar = Image.new("RGBA", (w, h), BAR_COL + (255,))
    bar.alpha_composite(tmp)
    return bar

def biopsy_num(b):                                          # "PD48838a" -> "B01" (matches the tree)
    m = re.search(r"biopsy0*(\d+)", bsf.paper_label(b)); return "B%02d" % int(m.group(1)) if m else b

def build_strip(members, h):
    members = [b for b in members if b in imgs]
    strip_imgs = [to_height(imgs[b], h) for b in members]
    strip = Image.new("RGBA", (sum(im.width for im in strip_imgs), h), (255, 255, 255, 255))
    d = ImageDraw.Draw(strip); nfont = ImageFont.truetype(_FONT, 78)   # B## corner label
    x = 0
    for b, im in zip(members, strip_imgs):
        strip.alpha_composite(im, (x, 0))                    # butted, no gaps
        d.text((x + 18, 12), biopsy_num(b), font=nfont,      # top-LEFT corner label (B1, B2, ...)
               fill=(0, 0, 0, 255), stroke_width=3, stroke_fill=(255, 255, 255, 255))
        x += im.width
    return strip

def save(canvas, suffix):                      # used by both the horizontal and vertical variants
    base = os.path.join(OUTDIR, f"histology_stacks_{DONOR}{suffix}")
    canvas.convert("RGB").save(base + ".png", dpi=(300, 300))
    canvas.convert("RGB").save(base + ".pdf", "PDF", resolution=300)
    print("wrote", base + ".png/.pdf   canvas:", canvas.size)

# ---- horizontal variants (two equal-height rows); skipped for --vertical-only -
if not VONLY:
    s1 = build_strip(PRIMARY, ROW_H_PX)
    s2 = build_strip(RELAPSE, ROW_H_PX)
    GAP = 24
    img_area = max(s1.width, s2.width)                     # image-area width (excludes the bar)
    W = BAR_PX + img_area
    ROWS = [("Index IT primary biopsies", s1), ("Index IT relapse & metastasis biopsies", s2)]

    def _compose(align):
        canvas = Image.new("RGBA", (W, 2 * ROW_H_PX + GAP), (255, 255, 255, 255))
        for ri, (title, s) in enumerate(ROWS):
            y = ri * (ROW_H_PX + GAP)
            off = 0 if align == "left" else (img_area - s.width) // 2    # left-aligned vs centred
            strip_x = BAR_PX + off
            canvas.alpha_composite(vbar(title, ROW_H_PX), (strip_x - BAR_PX, y))  # bar butts 1st image
            canvas.alpha_composite(s, (strip_x, y))
        return canvas

    save(_compose("center"), "")               # centred relapse row (existing version)
    save(_compose("left"),  "_leftaligned")    # relapse row moved back to the left

# ---- vertical variant: each stack is a COLUMN (images stacked top -> bottom) --
COL_W = 950                                    # common image width per column (px)
def to_width(im, w):
    return im.resize((w, max(1, round(im.height * w / im.width))), Image.LANCZOS)

def build_column(members, w):
    members = [b for b in members if b in imgs_v]
    col_imgs = [(b, to_width(imgs_v[b], w)) for b in members]
    col = Image.new("RGBA", (w, sum(im.height for _, im in col_imgs)), (255, 255, 255, 255))
    d = ImageDraw.Draw(col); nfont = ImageFont.truetype(_FONT, 70)   # B## corner label
    y = 0
    for b, im in col_imgs:
        col.alpha_composite(im, (0, y))                        # butted, no gaps
        d.text((16, y + 12), biopsy_num(b), font=nfont,        # top-left corner label
               fill=(0, 0, 0, 255), stroke_width=3, stroke_fill=(255, 255, 255, 255))
        y += im.height
    return col

HEAD_H = 200                                   # header-bar height (tall enough for a 2-line label)
def hbar(text, w, h=HEAD_H, fontsize=BAR_FONT):  # supports multi-line text, centred
    bar = Image.new("RGBA", (w, h), BAR_COL + (255,))
    d = ImageDraw.Draw(bar); font = ImageFont.truetype(_FONT, fontsize)
    l, t, r, b = d.multiline_textbbox((0, 0), text, font=font, align="center", spacing=8)
    d.multiline_text(((w - (r - l)) / 2 - l, (h - (b - t)) / 2 - t), text, font=font,
                     fill=(255, 255, 255, 255), align="center", spacing=8)
    return bar

# primary split across TWO columns (B01,B02 | B03,B04,B05); relapse in ONE column.
# Column 2 (B03-B05) sets the reference height; column 1 and the relapse column are
# widened so their stacked heights match column 2's.
COL1, COL2 = PRIMARY[:2], PRIMARY[2:]
def col_S(members):                             # sum(height/width) = column height per unit width
    return sum(imgs_v[b].height / imgs_v[b].width for b in members if b in imgs_v)
Href = COL_W * col_S(COL2)                      # reference column height (col 2 at COL_W)
def width_for(members):
    S = col_S(members); return int(round(Href / S)) if S > 0 else COL_W
W1, W2, WR = width_for(COL1), COL_W, width_for(RELAPSE)
p1 = build_column(COL1, W1)
p2 = build_column(COL2, W2)
rc = build_column(RELAPSE, WR)
GAPin, GAPgroup = 40, 90                        # gap within the primary pair / between primary & relapse
prim_w = W1 + GAPin + W2
Wv = prim_w + GAPgroup + WR
Hv = HEAD_H + max(p1.height, p2.height, rc.height)
vcanvas = Image.new("RGBA", (Wv, Hv), (255, 255, 255, 255))
vcanvas.alpha_composite(hbar("Index IT primary biopsies", prim_w), (0, 0))   # header over both primary cols
vcanvas.alpha_composite(p1, (0, HEAD_H))
vcanvas.alpha_composite(p2, (W1 + GAPin, HEAD_H))
rx = prim_w + GAPgroup
vcanvas.alpha_composite(hbar("Index IT relapse\n& metastasis biopsies", WR), (rx, 0))
vcanvas.alpha_composite(rc, (rx, HEAD_H))
print(f"  column widths: col1={W1} col2={W2} relapse={WR}; heights p1={p1.height} p2={p2.height} rc={rc.height}")
save(vcanvas, "_vertical")                      # 2 primary columns + 1 relapse column, height-matched
