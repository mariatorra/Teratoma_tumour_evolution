#!/usr/bin/env python3
"""
Supplementary figure: annotated histology + inter-microbiopsy distance matrix,
ONE lettered panel per tissue PIECE, several panels to an A4 sheet.

Per slide the microbiopsies are read, QC-filtered (annotations_round2.csv),
canonicalised (em->lo), position-overridden, then split into tissue pieces by a
spatial gap; each piece with >= 2 microbiopsies becomes a panel with its own
cropped histology (left) and distance-matrix heatmap (right).

Design choices:
  * histology is rendered here with no corner ID and no per-figure legend
    (a single DNA/RNA legend is shown once per page);
  * panels are headed by a simplified label (donor id alone if unambiguous, else
    the block / cut-range / piece needed to distinguish it);
  * outlines repeated with the same id inside one piece are de-duplicated.

Output: output/supplementary_histology_matrices.pdf  (multi-page A4)
"""
import os
import re
import csv
import glob
import math
import tempfile
from collections import defaultdict

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from PIL import Image

import sys
# teratoma_pipeline / build_annotations live in the sibling 05_spatial_variance/ folder
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "05_spatial_variance"))
import teratoma_pipeline as tp
from build_annotations import expand_ids, dedupe_block_slides

Image.MAX_IMAGE_PIXELS = None

# =============================================================================
# INPUT FILES - code-only repository; point these to your locally-obtained data.
# =============================================================================
SEQDIR        = "path/to/annotations"               # NDP.view annotation files (*.ndpi.ndpa)
ANNOT         = "path/to/annotations_round2.csv"    # per-cut QC / include table
OVERRIDES     = "path/to/position_overrides.csv"    # hand-curated collapsed positions
TREEDIR       = "path/to/rooted_trees"              # PD*/PD*_snv_tree_with_branch_length.tree
CENTROIDS     = "path/to/centroids_all.csv"         # microbiopsy centroids (from distances_only.py)
PAPER_MAP_CSV = "path/to/paper_id_map.csv"          # PD id -> paper id
OUTDIR        = "figures_output"                    # supplementary PDF + render cache written here
OUT = os.path.join(OUTDIR, "supplementary_histology_matrices.pdf")

GAP_UM = 8000.0          # cuts more than this apart (with nothing between) = separate pieces
PANELS_PER_PAGE = 2      # 2 per A4 page -> large, readable histology
A4 = (8.27, 11.69)       # inches, portrait
THUMB_TW = 4000          # histology background level width (px)
HIST_DPI = 400           # raster dpi for the histology panel (crisp ID labels)
HIST_LABEL = 30.0        # microbiopsy-ID font size in the histology render
HIST_DISPLAY_PX = 1600   # px the histology crop is held at in memory per cell. Only needs
                         # to be >= the embedded size (PDF_DPI x panel inches); larger just
                         # wastes RAM (24 cells are held at once per page).
PDF_DPI = 400            # savefig DPI for the composed pages: THIS sets the embedded
                         # histology-panel resolution in the final PDF (vector matrices are
                         # unaffected). The page is large, so the full-page raster buffer grows
                         # ~ DPI^2; lower this (e.g. 200) on a low-memory (~4 GB) machine.
GROUP_COLORS = {"DNA": "#3C5488", "RNA": "#00A087", "both": "#E64B35"}

# Slides to exclude outright: duplicate serial sections of a block that repeat
# microbiopsies already shown on the kept slide (keyed by section_id).
SKIP_SECTIONS = set()

# Per-donor phylogenetic trees live under data/trees/teratoma/.
PAGE_W_IN = 11.69            # page width (wide, one donor per page)
ROW_H_IN  = 2.5              # vertical space allocated per tissue piece
# distinct colour per tissue piece (skip tab10 grey #7 so a piece never looks like
# an un-annotated grey tree tip), shared by histology title / tree tips / matrix title
import matplotlib.cm as _cm
PIECE_COLORS = [_cm.tab10(i) for i in (0, 1, 2, 3, 4, 5, 6, 8, 9)]

# PD52568a and PD53754 are separate donors, each with its own tree; no donor-level
# remap is applied. (One section is remapped to its donor in SECTION_DONOR below.)
DONOR_REMAP  = {}
REMAP_NOTE   = {}
# tree tips to drop everywhere (kept out of the drawn tree and downstream analysis).
# PD48838f_lo0041 has no annotation (location unknown) so it violates the tree.
DROP_TIPS    = {"PD48838f_lo0041"}

# Donors to drop from all figures. Empty here: this package contains only the
# samples shown in the figures.
DROP_DONORS  = set()

# Donor-specific reasons a phylogeny could not be built (checked before the
# generic DNA-cut-count rule below).
NO_TREE_NOTE = {
    "PD55141": "no tree from our pipeline:\npost-pubertal testicular teratoma;\ncopy-number changes preclude our\ntree-building design",
    "PD53761": "no phylogeny:\nonly two DNA microbiopsies\n(a tree needs ≥ 3)",
    "PD53756": "no phylogeny:\nlow VAF (polyclonal);\ntree pipeline needs clonal mutations",
    "PD53752": "no phylogeny:\nlow VAF (polyclonal);\ntree pipeline needs clonal mutations",
    "PD53757": "no phylogeny:\nlow VAF (polyclonal);\ntree pipeline needs clonal mutations",
}

# Trees that WERE built but had one or more include-list tips dropped by the
# binomial clonality filter (low VAF / polyclonal). A short note is drawn under
# each of these phylogenies. (PD53751 is why its tree shows 2 tips: built from 3,
# one low-VAF tip removed.)
TIPS_REMOVED = {"PD48838", "PD52570", "PD53751", "PD53754", "PD55138"}
TIPS_REMOVED_NOTE = "low VAF (polyclonal) tip(s) removed from the tree"

# ---- paper-facing sample names (from analysis/paper_id_map.csv) ----------------
# maps internal PD ids to the manuscript names: patient PD48838 -> IT_index,
# biopsy PD48838a -> IT_index_biopsy01, etc.
_PAT_MAP, _BIO_MAP = {}, {}
if os.path.exists(PAPER_MAP_CSV):
    for _r in csv.DictReader(open(PAPER_MAP_CSV)):
        (_PAT_MAP if _r["level"] == "patient" else _BIO_MAP)[_r["id"]] = _r["paper_id"]
def paper_patient(pd):
    return _PAT_MAP.get(pd, pd)
def paper_label(s):
    return re.sub(r"PD\d+[a-z]", lambda m: _BIO_MAP.get(m.group(0), m.group(0)), s)

def cut_tag(sample):
    """B#/C# nomenclature matching the phylogeny and main figure: C<n> for a DNA
    (lo) microbiopsy, R<n> for an RNA (ro) microbiopsy (DNA and RNA share cut
    numbers within a biopsy, so they must be distinguished)."""
    m = re.search(r"_(lo|ro|em)0*(\d+)", sample)
    if not m:
        return sample.split("_")[-1]
    return ("R" if m.group(1) == "ro" else "C") + m.group(2)

def panel_title(s):
    """Panel heading in B# nomenclature, e.g. PD48838a -> 'IT_index B1',
    PD52561a_b2_1 -> 'IT07 B1 (R) b2 p1'."""
    t = paper_label(s)
    t = re.sub(r"_biopsy0*(\d+)", r" B\1", t)      # _biopsy01 -> ' B1'
    t = re.sub(r"_R(?=_|$| )", " (R)", t)          # relapse marker
    t = re.sub(r"_b(\d+)", r" b\1", t)             # block
    t = re.sub(r"_(\d+)$", r" p\1", t)             # piece index
    return t.strip()


def section_id(p):
    s = re.sub(r"\.ndpi$", "", os.path.basename(p))
    return re.sub(r"\s*-\s*\d{4}-\d{2}-\d{2}\s+\d{2}\.\d{2}\.\d{2}.*$", "", s).strip()


def load_overrides():
    o = {}
    if os.path.exists(OVERRIDES):
        for r in csv.DictReader(open(OVERRIDES)):
            o[r["sample"].strip()] = (float(r["x_um"]), float(r["y_um"]))
    return o


# Cuts that are phylogeny tree tips but whose only outline is QC-flagged include=0;
# force them back in so the supplementary histology matches the tree. B03-C41 /
# PD48838d_lo0041: its outline is recorded as PD48838d_em0041 (include=0), which
# expand_ids canonicalises to PD48838d_lo0041.
FORCE_INCLUDE = {"PD48838d_lo0041"}


def load_cuts(ndpa, annot, over):
    """Included, canonicalised, position-overridden microbiopsies for one slide."""
    cuts = tp.parse_ndpa(ndpa)
    cuts, _ = tp.resolve_style(cuts, annot)
    out = []
    for c in cuts:
        ex = expand_ids(c["sample"])
        canon = ex[0] if ex else c["sample"]
        if not c.get("include", True) and canon not in FORCE_INCLUDE:
            continue
        if ex:
            c["sample"] = ex[0]
        if c["sample"] in DROP_TIPS:               # dropped everywhere (e.g. PD48838f_lo0041,
            continue                               # no valid location; leaks in via a compound outline)
        c["label"] = cut_tag(c["sample"])          # B#/C# nomenclature (C<n> DNA, R<n> RNA)
        if not c.get("group"):                     # infer DNA/RNA (and its colour) from the cut id
            pref = re.search(r"_(lo|ro)", c["sample"])   # when the group field is blank, so it is not
            if pref:                                     # left on the default red/orange "both" colour
                c["group"] = "DNA" if pref.group(1) == "lo" else "RNA"
                c["color"] = GROUP_COLORS[c["group"]]
        if c["sample"] in over:
            # Collapse this cut onto its retained piece: move the centroid AND
            # translate the outline polygon by the same delta, so the drawn
            # outline (and hence the crop window) follow the override instead of
            # leaving a stray shape on the other tissue fragment.
            ox_nm, oy_nm = over[c["sample"]][0] * 1e3, over[c["sample"]][1] * 1e3
            cx0, cy0 = c["centroid_nm"]
            dx, dy = ox_nm - cx0, oy_nm - cy0
            c["points_nm"] = [(px + dx, py + dy) for px, py in c["points_nm"]]
            c["centroid_nm"] = (ox_nm, oy_nm)
        out.append(c)
    return out


def cluster_pieces(cuts, gap_um):
    """Single-linkage clustering of cuts into tissue pieces by centroid gap."""
    n = len(cuts)
    parent = list(range(n))
    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]; i = parent[i]
        return i
    P = [(c["centroid_nm"][0] / 1e3, c["centroid_nm"][1] / 1e3) for c in cuts]
    for i in range(n):
        for j in range(i + 1, n):
            if math.hypot(P[i][0] - P[j][0], P[i][1] - P[j][1]) <= gap_um:
                parent[find(i)] = find(j)
    comp = defaultdict(list)
    for i, c in enumerate(cuts):
        comp[find(i)].append(c)
    pieces = list(comp.values())
    pieces.sort(key=lambda cs: (min(c["centroid_nm"][1] for c in cs),
                                min(c["centroid_nm"][0] for c in cs)))
    return pieces


def dedupe_same_id(cuts):
    """Drop repeat outlines that carry an identical id within one piece (keep first)."""
    seen, out = set(), []
    for c in cuts:
        if c["sample"] in seen:
            continue
        seen.add(c["sample"]); out.append(c)
    return out


def matrix(cuts):
    ids = [cut_tag(c["sample"]) for c in cuts]
    xy = np.array([[c["centroid_nm"][0] / 1e3, c["centroid_nm"][1] / 1e3] for c in cuts])
    D = np.sqrt(((xy[:, None, :] - xy[None, :, :]) ** 2).sum(-1))
    return ids, D


# --------------------------------------------------------------------------- #
#  panel labels
# --------------------------------------------------------------------------- #
# the PD52568c slide was relabelled PD53754c, so force its section to group
# under PD53754 (the section keeps its physical-slide filename PD52568c_c1_s1-3)
SECTION_DONOR = {"PD52568c_c1_s1-3": "PD53754c"}
def donor_of(sec):
    if sec in SECTION_DONOR:
        return SECTION_DONOR[sec]
    m = re.search(r"PD\d+[a-z]", sec); return m.group(0) if m else sec

def block_of(sec):
    """Block id for a slide. Slides with an explicit _b(N) use it; single-block
    scans (named ..._c1_s...) are treated as block 1."""
    m = re.search(r"_b(\d+)", sec)
    return f"b{m.group(1)}" if m else "b1"

def cutrange_of(sec):
    m = re.search(r"_(c\d+(?:-\d+)?)", sec); return m.group(1) if m else None


def assign_labels(panels):
    """Heading that uniquely identifies each panel with the fewest suffixes:
      * a donor with one panel  -> donor alone            (e.g. PD57058c)
      * blocks otherwise distinct-> donor_block           (e.g. PD53751a_b1/_b2)
      * several panels in one block -> donor_block_N       (e.g. PD52561a_b2_1/_2/_3)
    """
    by = defaultdict(list)
    for p in panels:
        by[p["donor"]].append(p)
    for donor, ps in by.items():
        if len(ps) == 1:
            ps[0]["label"] = donor
            continue
        by_block = defaultdict(list)
        for p in ps:
            by_block[p["block"]].append(p)
        for block, qs in by_block.items():
            if len(qs) == 1:
                qs[0]["label"] = f"{donor}_{block}"
            else:
                for i, q in enumerate(sorted(qs, key=lambda p: (p["section"], p["piece"])), 1):
                    q["label"] = f"{donor}_{block}_{i}"


# --------------------------------------------------------------------------- #
#  drawing
# --------------------------------------------------------------------------- #
def draw_matrix(fig, hm_rect, cb_rect, ids, D, color="black", title="Inter-microbiopsy distance"):
    """Draw the heatmap + its own colourbar at FIXED figure-fraction rects, so
    nothing is stolen/reflowed and the matrix never runs off the page edge."""
    ax = fig.add_axes(hm_rect)
    im = ax.imshow(D, cmap="viridis", aspect="equal")
    n = len(ids)
    fs = 6.5 if n <= 12 else (5 if n <= 20 else 4)
    ax.set_xticks(range(n)); ax.set_xticklabels(ids, rotation=90, fontsize=fs)
    ax.set_yticks(range(n)); ax.set_yticklabels(ids, fontsize=fs)
    ax.tick_params(length=2)
    if n <= 6:
        for i in range(n):
            for j in range(n):
                ax.text(j, i, f"{D[i, j]:.0f}", ha="center", va="center", fontsize=6, color="white")
    cax = fig.add_axes(cb_rect)
    cb = fig.colorbar(im, cax=cax)
    cb.set_label("µm", fontsize=7); cb.ax.tick_params(labelsize=6)
    ax.set_title(title, fontsize=8, color=color, fontweight="bold", pad=3)


# --------------------------------------------------------------------------- #
#  phylogenetic tree (one per donor, drawn in the middle column)
# --------------------------------------------------------------------------- #
def _parse_newick(s):
    s = s.strip().rstrip(";"); pos = [0]
    def node():
        ch = []
        if s[pos[0]] == "(":
            pos[0] += 1
            while True:
                ch.append(node())
                if s[pos[0]] == ",": pos[0] += 1; continue
                if s[pos[0]] == ")": pos[0] += 1; break
        m = re.match(r"[^,:()]*", s[pos[0]:]); name = m.group(0); pos[0] += len(name)
        bl = 0.0
        if pos[0] < len(s) and s[pos[0]] == ":":
            pos[0] += 1; m = re.match(r"[-0-9.eE+]+", s[pos[0]:]); bl = float(m.group(0)); pos[0] += len(m.group(0))
        return dict(name=name, bl=bl, ch=ch)
    return node()


def _ntips(n):
    return 1 if not n["ch"] else sum(_ntips(c) for c in n["ch"])


def _tree_layout(root):
    for nd in [root]:                                  # ladderize (small clades first)
        pass
    def ladder(n):
        for c in n["ch"]: ladder(c)
        n["ch"].sort(key=_ntips)
    ladder(root)
    tips = []
    def collect(n):
        if not n["ch"]: tips.append(n)
        for c in n["ch"]: collect(c)
    collect(root)
    for i, t in enumerate(tips): t["y"] = i
    def setx(n, x):
        n["x"] = x + n["bl"]
        for c in n["ch"]: setx(c, n["x"])
    setx(root, 0.0)
    def sety(n):
        if n["ch"]:
            for c in n["ch"]: sety(c)
            n["y"] = sum(c["y"] for c in n["ch"]) / len(n["ch"])
    sety(root)
    return tips


def _prune_tips(node, drop):
    """Remove named leaves and collapse the resulting unifurcations (summing edges)."""
    if not node["ch"]:
        return None if node["name"] in drop else node
    node["ch"] = [c for c in (_prune_tips(c, drop) for c in node["ch"]) if c]
    if len(node["ch"]) == 1:                      # suppress unary node
        ch = node["ch"][0]; ch["bl"] += node["bl"]; return ch
    return node if node["ch"] else None


def draw_tree(ax, newick, tip_color):
    """Rectangular phylogram (root at left); tip labels/markers coloured by the
    tissue piece each microbiopsy belongs to (tip_color maps full tip name->rgba)."""
    root = _parse_newick(newick)
    if DROP_TIPS:
        root = _prune_tips(root, DROP_TIPS) or root
    tips = _tree_layout(root)
    n = len(tips); maxx = max((t["x"] for t in tips), default=1.0) or 1.0
    def rec(nd):
        if nd["ch"]:
            ys = [c["y"] for c in nd["ch"]]
            ax.plot([nd["x"], nd["x"]], [min(ys), max(ys)], color="0.45", lw=0.8, zorder=1)
            for c in nd["ch"]:
                ax.plot([nd["x"], c["x"]], [c["y"], c["y"]], color="0.45", lw=0.8, zorder=1); rec(c)
    rec(root)
    fs = max(4.0, min(8.0, 380.0 / max(n, 1)))
    for t in tips:
        col = tip_color.get(t["name"], "0.65")
        lbl = "" if t["name"] == "Ancestral" else re.sub(r"^PD\d+[a-z]?_", "", t["name"])
        ax.plot(t["x"], t["y"], "o", ms=2.6, color=col, zorder=2)
        ax.text(t["x"] + 0.02 * maxx, t["y"], lbl, va="center", ha="left", fontsize=fs, color=col)
    ax.set_xlim(-0.02 * maxx, 1.45 * maxx); ax.set_ylim(-1, n)
    ax.axis("off")
    ax.set_title("Phylogeny (SNVs)", fontsize=9, fontweight="bold")


def load_tree(donor_pd):
    p = os.path.join(TREEDIR, donor_pd, f"{donor_pd}_snv_tree_with_branch_length.tree")
    return open(p).read() if os.path.exists(p) else None


def _donor_cut_counts():
    """donor PD-id -> (n DNA 'lo' cuts, n RNA 'ro' cuts) annotated, from centroids."""
    counts = {}
    if not os.path.exists(CENTROIDS):
        return counts
    for r in csv.DictReader(open(CENTROIDS)):
        pd = re.search(r"PD\d+", r.get("patient") or r.get("sample") or "")
        if not pd:
            continue
        pd = DONOR_REMAP.get(pd.group(0), pd.group(0))
        lo, ro = counts.get(pd, (0, 0))
        s = r["sample"]
        counts[pd] = (lo + ("_lo" in s), ro + ("_ro" in s))
    return counts


def no_tree_reason(donor_pd, counts):
    """A short, human-readable reason a donor has no phylogeny in the figure."""
    if donor_pd in REMAP_NOTE:
        return REMAP_NOTE[donor_pd]
    if donor_pd in NO_TREE_NOTE:                 # donor-specific reasons (VAF, CNAs, too few cuts)
        return NO_TREE_NOTE[donor_pd]
    n_lo, n_ro = counts.get(donor_pd, (0, 0))
    if n_lo == 0:
        return "no phylogeny:\nRNA microbiopsies only\n(no DNA to build a tree)"
    if n_lo < 3:                                 # tree building requires >= 3 DNA microbiopsies
        noun = "microbiopsy" if n_lo == 1 else "microbiopsies"
        return f"no phylogeny:\nonly {n_lo} DNA {noun}\n(a tree needs ≥ 3)"
    return f"no phylogeny:\n{n_lo} DNA microbiopsies —\ntree not yet generated\n(Sanger pipeline)"


CACHE = os.path.join(OUTDIR, "_supp_cache")
LEGEND_HANDLES = [
    Line2D([0], [0], marker="o", color="w", markerfacecolor=GROUP_COLORS["DNA"],
           markeredgecolor="k", markersize=11, label="DNA (WGS)"),
    Line2D([0], [0], marker="o", color="w", markerfacecolor=GROUP_COLORS["RNA"],
           markeredgecolor="k", markersize=11, label="RNA"),
]


def list_files():
    files = [f for f in glob.glob(os.path.join(SEQDIR, "**", "*.ndpi.ndpa"), recursive=True)
             if not re.search(r"(?i)fig", f) and section_id(f[:-5]) not in SKIP_SECTIONS]
    return dedupe_block_slides(files)


def render_one(ndpa):
    """Render one slide's per-piece thumbnails + write its panel metadata to CACHE.
    Run as its own (bounded) process so a slow/stuck NDPI decode can't block the rest."""
    import json
    os.makedirs(CACHE, exist_ok=True)
    annot = tp.load_annotations(ANNOT); over = load_overrides()
    sec = section_id(ndpa[:-5]); safe = re.sub(r"[^A-Za-z0-9._-]+", "_", sec)
    cuts = load_cuts(ndpa, annot, over)
    panels = []
    if cuts:
        pieces = cluster_pieces(cuts, GAP_UM); npieces = len(pieces)
        ndpi = tp.NDPI(ndpa[:-5])
        for pidx, pc in enumerate(pieces, 1):
            pc = dedupe_same_id(pc)
            if len(pc) < 2:                                   # no matrix without a pair
                continue
            stem = os.path.join(CACHE, f"{safe}_p{pidx}")
            paths, _ = tp.render_figure(ndpi, pc, {}, "", stem, target_width=THUMB_TW,
                                        formats=("png",), dpi=HIST_DPI, max_bg_px=5200,
                                        label_size=HIST_LABEL, dot_size=8.0, line_width=5.0)
            ids, D = matrix(pc)
            panels.append(dict(section=sec, donor=donor_of(sec), block=block_of(sec),
                               cutrange=cutrange_of(sec), piece=pidx, npieces=npieces,
                               png=os.path.basename(paths[0]), ids=ids, D=D.tolist()))
        ndpi.close()
    json.dump({"section": sec, "panels": panels}, open(os.path.join(CACHE, safe + ".json"), "w"))
    print(f"[ok] {sec}: {len(panels)} panel(s)")


def _load_panels():
    import json
    panels = []
    for jf in sorted(glob.glob(os.path.join(CACHE, "*.json"))):
        for p in json.load(open(jf))["panels"]:
            if p["section"] in SKIP_SECTIONS:
                continue
            p["donor"] = donor_of(p["section"])
            p["block"] = block_of(p["section"])
            p["cutrange"] = cutrange_of(p["section"])
            p["png"] = os.path.join(CACHE, p["png"]); p["D"] = np.array(p["D"])
            panels.append(p)
    for p in panels:                                     # safety: no repeated ids in a matrix
        if len(set(p["ids"])) != len(p["ids"]):
            dup = sorted({x for x in p["ids"] if p["ids"].count(x) > 1})
            raise ValueError(f"duplicate labels in {p['section']} piece{p['piece']}: {dup}")
    assign_labels(panels)
    return panels


def _paper_order_key(pd):
    """Sort donors by their manuscript paper id in numerical order (IT01, IT02, ...).
    Groups by tumour-type prefix (IT, MT, GCT, YST, DYS); the index case IT_index
    sorts first within IT; anything unmatched falls to the end alphabetically."""
    pp = paper_patient(pd)
    m = re.match(r"([A-Za-z]+)_?(\d+)?", pp)
    prefix = m.group(1) if m else pp
    num = int(m.group(2)) if (m and m.group(2)) else -1   # no number (IT_index) -> first in its group
    group = {"IT": 0, "MT": 1, "GCT": 2, "YST": 3, "DYS": 4}.get(prefix, 9)
    return (group, prefix, num, pp)


def compose(out=None, donors=None, no_tree=False):
    """One page per donor: stacked histology (left) | donor phylogeny (middle) |
    stacked distance matrices (right). Each matrix is vertically centred (level)
    with its histology, and pieces are colour-linked across the three columns.
    no_tree=True drops the phylogeny and lays histology+matrix pairs out in a grid
    (larger images/matrices, packed to minimise white space)."""
    from collections import OrderedDict
    out = out or OUT
    panels = _load_panels()
    if not panels:
        print("no panels cached; run --render-one first"); return
    counts = _donor_cut_counts()
    bydonor = OrderedDict()
    for p in sorted(panels, key=lambda p: (int(re.search(r"PD(\d+)", p["donor"]).group(1)),
                                           p["label"], p["piece"])):
        pd = re.search(r"PD\d+", p["donor"]).group(0)
        pd = DONOR_REMAP.get(pd, pd)
        if pd in DROP_DONORS:
            continue
        bydonor.setdefault(pd, []).append(p)
    if donors:
        bydonor = OrderedDict((k, v) for k, v in bydonor.items() if k in donors)

    # order pages by manuscript paper id (IT01, IT02, ...) rather than PD number
    bydonor = OrderedDict(sorted(bydonor.items(), key=lambda kv: _paper_order_key(kv[0])))

    if no_tree:
        # flatten every tissue piece (in donor / paper-id order) and flow them into
        # a continuous grid so multiple donors share each page
        items = [(pd, i, p) for pd, pcs in bydonor.items() for i, p in enumerate(pcs)]
        _render_grid_all(out, items)
        print(f"{len(items)} tissue-piece cells across {len(bydonor)} donors -> {out}")
        return
    with PdfPages(out) as pdf:
        for pd, pcs in bydonor.items():
            _render_donor_page(pdf, pd, pcs, counts)
    print(f"{len(bydonor)} donor page(s) -> {out}")


def _render_donor_page(pdf, donor_pd, pcs, counts):
    n = len(pcs)
    page_h = 1.2 + n * ROW_H_IN                                   # inches; grows with piece count
    fig = plt.figure(figsize=(PAGE_W_IN, page_h))
    fig.text(0.03, 1 - 0.30 / page_h, paper_patient(donor_pd), ha="left", va="top", fontsize=18, fontweight="bold")
    fig.legend(handles=LEGEND_HANDLES, loc="upper right", ncol=2, frameon=False,
               fontsize=10, bbox_to_anchor=(0.99, 1 - 0.08 / page_h))

    colmap = {i: PIECE_COLORS[i % len(PIECE_COLORS)] for i in range(n)}
    tip_color = {}
    for i, p in enumerate(pcs):
        for cid in p["ids"]:
            tip_color[f"{p['donor']}_{cid}"] = colmap[i]

    top = 1 - 0.9 / page_h
    bot = 0.4 / page_h
    band_h = (top - bot) / n
    HX0, HW = 0.03, 0.37                                          # histology column
    TX0, TW = 0.43, 0.26                                          # tree column
    MX0     = 0.74                                                # matrix heatmap left

    for i, p in enumerate(pcs):
        band_top = top - i * band_h
        band_bot = band_top - band_h
        col = colmap[i]
        # histology, vertically centred in the band (title in the piece colour)
        axh = fig.add_axes([HX0, band_bot + 0.11 * band_h, HW, 0.78 * band_h]); axh.set_anchor("C")
        img = Image.open(p["png"]); img.thumbnail((1300, 1300))
        axh.imshow(img); axh.axis("off")
        axh.set_title(panel_title(p["label"]), color=col, fontsize=10, fontweight="bold", loc="left")
        # matrix square, vertically centred in the same band -> level with histology
        side_y = 0.62 * band_h
        side_x = side_y * page_h / PAGE_W_IN                      # square in display units
        m_bot  = band_bot + (band_h - side_y) / 2.0
        draw_matrix(fig, [MX0, m_bot, side_x, side_y],
                    [MX0 + side_x + 0.006, m_bot, 0.010, side_y],
                    p["ids"], p["D"], color=col, title=panel_title(p["label"]))

    # phylogenetic tree spans the full stacked height in the middle column
    axt = fig.add_axes([TX0, bot, TW, top - bot])
    newick = None if donor_pd in REMAP_NOTE else load_tree(donor_pd)   # remapped donors -> re-build note
    if newick:
        draw_tree(axt, newick, tip_color)
        if donor_pd in TIPS_REMOVED:                     # note dropped low-VAF (polyclonal) tips
            axt.text(0.5, -0.02, TIPS_REMOVED_NOTE, transform=axt.transAxes,
                     ha="center", va="top", fontsize=8.5, color="grey", style="italic")
    else:
        axt.axis("off")
        axt.text(0.5, 0.5, no_tree_reason(donor_pd, counts), ha="center", va="center",
                 fontsize=10.5, color="grey", style="italic")
    pdf.savefig(fig, dpi=PDF_DPI); plt.close(fig)


def _render_grid_all(out, items, ncols=4, rows_per_page=6):
    """No-tree layout: every tissue piece is a histology + distance-matrix cell,
    flowed (in donor / paper-id order) into a continuous grid so multiple donors
    appear per page. `items` is a list of (donor_pd, piece_index_within_donor, panel)."""
    cell_w_in, cell_h_in = 4.7, 3.0
    per_page = ncols * rows_per_page
    page_w = ncols * cell_w_in
    page_h = 0.6 + rows_per_page * cell_h_in            # fixed page -> uniform cell size across pages
    with PdfPages(out) as pdf:
        for start in range(0, len(items), per_page):
            chunk = items[start:start + per_page]
            fig = plt.figure(figsize=(page_w, page_h))
            fig.legend(handles=LEGEND_HANDLES, loc="upper right", ncol=3, frameon=False,
                       fontsize=10, bbox_to_anchor=(0.995, 1 - 0.06 / page_h))
            LM, RM = 0.015, 0.985                          # page side margins (keep cells on-page)
            top, bot = 1 - 0.5 / page_h, 0.03
            gh, gw = (top - bot) / rows_per_page, (RM - LM) / ncols
            for k, (donor_pd, i, p) in enumerate(chunk):
                r, c = divmod(k, ncols)
                cl, ct = LM + c * gw, top - r * gh
                cb = ct - gh
                col = PIECE_COLORS[i % len(PIECE_COLORS)]
                axh = fig.add_axes([cl + 0.02 * gw, cb + 0.09 * gh, 0.48 * gw, 0.80 * gh]); axh.set_anchor("C")
                img = Image.open(p["png"]); img.thumbnail((HIST_DISPLAY_PX, HIST_DISPLAY_PX))
                axh.imshow(img); axh.axis("off")
                axh.set_title(panel_title(p["label"]), color=col, fontsize=11, fontweight="bold", loc="left")
                side_x = 0.34 * gw
                side_y = side_x * page_w / page_h
                if side_y > 0.80 * gh:
                    side_y = 0.80 * gh; side_x = side_y * page_h / page_w
                mx0   = cl + 0.54 * gw                      # matrix + colourbar stay within the cell
                m_bot = cb + (gh - side_y) / 2.0
                draw_matrix(fig, [mx0, m_bot, side_x, side_y],
                            [mx0 + side_x + 0.006, m_bot, 0.010, side_y],
                            p["ids"], p["D"], color=col, title=panel_title(p["label"]))
            pdf.savefig(fig, dpi=PDF_DPI); plt.close(fig)


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--render-one", metavar="NDPA")
    ap.add_argument("--compose", action="store_true")
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--donors", help="comma-separated PD ids to render (subset), e.g. PD48838,PD57058")
    ap.add_argument("--out", help="output PDF path (default: the standard supplementary PDF)")
    ap.add_argument("--no-tree", action="store_true",
                    help="drop the phylogeny; grid of larger histology+matrix pairs")
    a = ap.parse_args()
    if a.list:
        print("\n".join(list_files()))
    elif a.render_one:
        render_one(a.render_one)
    elif a.compose:
        donors = [d.strip() for d in a.donors.split(",")] if a.donors else None
        out = a.out or (os.path.join(os.path.dirname(OUT), "supplementary_histology_matrices_notree.pdf")
                        if a.no_tree else None)
        compose(out=out, donors=donors, no_tree=a.no_tree)
    else:
        ap.print_help()


if __name__ == "__main__":
    main()
