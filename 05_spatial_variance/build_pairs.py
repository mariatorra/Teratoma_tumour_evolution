#!/usr/bin/env python3
"""
Assemble the within-section pair table that the hypothesis test consumes.

For every tumour tree, take all pairs of tips that lie on the SAME physical
section (the only place a spatial distance is defined) and record:

    phylo_topo  : topological distance (edge count) between the two tips
    spatial_um  : Euclidean centroid distance in microns (same-section frame)
    histo_diff  : 0 if identical histology_level3, else 1

Spatial centroids are computed directly from the NDPA annotations (polygon area
centroid, nm -> µm) so this script does not depend on any other pipeline output.

Outputs:
    pairs.csv            one row per usable within-section pair
    section_summary.csv  per section: n cuts, n pairs, histology heterogeneity
"""
import os
import re
import csv
import sys
import glob
import math
import argparse

HERE = os.path.dirname(os.path.abspath(__file__))

# =============================================================================
# INPUT FILES - code-only repository; point these to your locally-obtained data
# (see the Methods section of the manuscript). No data are distributed here.
# =============================================================================
TREE_DIR     = "path/to/rooted_trees"                 # PD*/PD*_snv_tree_with_branch_length.tree
ANNOT_DIR    = "path/to/annotations"                  # NDP.view annotation files (*.ndpi.ndpa)
DNA_CALLS    = "path/to/histology_calls_dna.csv"      # per-cut histology calls (DNA pass)
OVERRIDES_CSV = "path/to/position_overrides.csv"      # optional hand-curated collapsed positions
OUT_DIR      = "spatial_output"                       # pairs.csv is written here

# tree tips to drop from all pairs (kept consistent with the supplementary figure)
DROP_TIPS = {"PD48838f_lo0041"}
sys.path.insert(0, HERE)                               # teratoma_pipeline, build_annotations, treetools
import teratoma_pipeline as tp                         # parse_ndpa, polygon_centroid
from build_annotations import expand_ids, dedupe_block_slides   # canonicalise titles; 1 slide/block
from treetools import parse_newick, topological_distances, patristic_distances


def section_id(p):
    s = re.sub(r"\.ndpi$", "", os.path.basename(p))
    return re.sub(r"\s*-\s*\d{4}-\d{2}-\d{2}\s+\d{2}\.\d{2}\.\d{2}.*$", "", s).strip()


def spatial_index(seqdir, exclude=r"(?i)fig"):
    """canonical sample id -> (section, x_um, y_um). Compound/annotated titles are
    expanded so every id an outline represents inherits that outline's centroid.
    Figure-variant files are skipped."""
    ex = re.compile(exclude) if exclude else None
    out = {}
    files = [f for f in glob.glob(os.path.join(seqdir, "**", "*.ndpi.ndpa"), recursive=True)
             if not (ex and ex.search(f))]
    for ndpa in dedupe_block_slides(files):              # one (most complete) slide per block
        sec = section_id(ndpa[:-5])
        for c in tp.parse_ndpa(ndpa):
            xy = (sec, c["centroid_nm"][0] / 1e3, c["centroid_nm"][1] / 1e3)
            for sid in (expand_ids(c["sample"]) or [c["sample"]]):
                out[sid] = xy
    return out


def histology_index(dna_csv, col="histology_level3"):
    with open(dna_csv, newline="", encoding="latin1") as f:
        return {r["sample_id"].strip(): (r.get(col) or "").strip()
                for r in csv.DictReader(f) if r.get("sample_id", "").strip()}


def piece_index(spatial, gap_um):
    """Assign each cut to a tissue-piece within its section by single-linkage.

    A slide (section) can carry several physically separate tissue fragments.
    Two cuts join the same piece if within `gap_um` of each other; the transitive
    closure gives connected components (= pieces). Returns {sample: (section, piece#)}
    so callers can require two cuts to share a piece before measuring distance -
    otherwise a distance would bridge the empty glass between fragments.
    """
    by_sec = {}
    for sid, (sec, x, y) in spatial.items():
        by_sec.setdefault(sec, []).append((sid, x, y))
    out = {}
    for sec, pts in by_sec.items():
        parent = list(range(len(pts)))
        def find(i):
            while parent[i] != i:
                parent[i] = parent[parent[i]]; i = parent[i]
            return i
        for i in range(len(pts)):
            for j in range(i + 1, len(pts)):
                if math.hypot(pts[i][1] - pts[j][1], pts[i][2] - pts[j][2]) <= gap_um:
                    parent[find(i)] = find(j)
        roots = {}
        for i, (sid, x, y) in enumerate(pts):
            r = find(i)
            out[sid] = (sec, roots.setdefault(r, len(roots)))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--treedir", default=TREE_DIR)
    ap.add_argument("--seqdir", default=ANNOT_DIR)
    ap.add_argument("--dna", default=DNA_CALLS)
    ap.add_argument("--histo-col", default="histology_level3")
    ap.add_argument("--piece-gap-um", type=float, default=8000.0,
                    help="a slide can hold several separate tissue fragments; cuts are grouped into "
                         "pieces by single-linkage at this gap (µm) and distances are only computed "
                         "WITHIN a piece (never bridging the empty glass between fragments)")
    ap.add_argument("--overrides", default=OVERRIDES_CSV,
                    help="optional CSV (sample,x_um,y_um) of hand-curated collapsed positions; overrides the "
                         "annotation centroid so a cut stranded on a separate fragment is placed on the reference piece")
    ap.add_argument("--outdir", default=OUT_DIR)
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    spatial = spatial_index(args.seqdir)
    # apply hand-curated position overrides (e.g. PD48838e_lo0045 collapsed onto the left piece)
    if args.overrides and os.path.exists(args.overrides):
        for r in csv.DictReader(open(args.overrides)):
            sid = r["sample"].strip()
            if sid in spatial:
                sec = spatial[sid][0]                        # keep its section, move only the coordinate
                spatial[sid] = (sec, float(r["x_um"]), float(r["y_um"]))
                print(f"override: {sid} -> ({float(r['x_um']):.0f}, {float(r['y_um']):.0f}) µm  [{r.get('source','')}]")
    histo = histology_index(args.dna, args.histo_col)
    piece = piece_index(spatial, args.piece_gap_um)          # sample -> (section, piece#)
    npieces = {}
    for (sec, pc) in piece.values():
        npieces[sec] = max(npieces.get(sec, 0), pc + 1)
    multi = {s: n for s, n in npieces.items() if n > 1}
    if multi:
        print(f"multi-fragment slides (gap {args.piece_gap_um:.0f} µm) — distances kept within fragment only:")
        for s, n in sorted(multi.items()):
            print(f"  {s}: {n} pieces")
    trees = sorted(glob.glob(os.path.join(args.treedir, "*", "*_snv_tree_with_branch_length.tree")))

    pair_rows, sec_stats = [], {}
    for tf in trees:
        tumour = re.match(r"(PD\d+)", os.path.basename(tf)).group(1)
        root = parse_newick(open(tf).read())
        names, D = topological_distances(root)          # edge count
        names_p, P = patristic_distances(root)          # summed branch length (SNVs)
        row  = {n: i for i, n in enumerate(names)}
        rowp = {n: i for i, n in enumerate(names_p)}
        # tips usable = have spatial centroid AND histology (and not explicitly dropped)
        usable = [n for n in names if n in spatial and histo.get(n) and n not in DROP_TIPS]
        for a in range(len(usable)):
            for b in range(a + 1, len(usable)):
                na, nb = usable[a], usable[b]
                seca, xa, ya = spatial[na]
                secb, xb, yb = spatial[nb]
                if seca != secb:                  # within-section only
                    continue
                if piece[na] != piece[nb]:        # within tissue-piece only (no fragment bridging)
                    continue
                dist = math.hypot(xa - xb, ya - yb)
                hdiff = 0 if histo[na] == histo[nb] else 1
                pair_rows.append([tumour, seca, na, nb, int(D[row[na], row[nb]]),
                                  round(float(P[rowp[na], rowp[nb]]), 2),
                                  round(dist, 1), hdiff, histo[na], histo[nb]])
                s = sec_stats.setdefault(seca, dict(tumour=tumour, cuts=set(), npairs=0, ndiff=0, histos=set()))
                s["cuts"].add(na); s["cuts"].add(nb); s["npairs"] += 1; s["ndiff"] += hdiff
                s["histos"].add(histo[na]); s["histos"].add(histo[nb])

    with open(os.path.join(args.outdir, "pairs.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["tumour", "section", "cutA", "cutB", "phylo_topo", "phylo_patristic", "spatial_um", "histo_diff", "histoA", "histoB"])
        w.writerows(pair_rows)

    with open(os.path.join(args.outdir, "section_summary.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["section", "tumour", "n_cuts", "n_pairs", "n_histologies", "frac_pairs_diff_histology"])
        for sec, s in sorted(sec_stats.items()):
            frac = s["ndiff"] / s["npairs"] if s["npairs"] else 0
            w.writerow([sec, s["tumour"], len(s["cuts"]), s["npairs"], len(s["histos"]), round(frac, 3)])

    ntum = len({r[0] for r in pair_rows})
    nsec = len(sec_stats)
    ndiff = sum(r[6] for r in pair_rows)
    print(f"pairs.csv: {len(pair_rows)} within-section pairs | {nsec} sections | {ntum} tumours")
    print(f"  histology-discordant pairs: {ndiff} ({100*ndiff/max(1,len(pair_rows)):.0f}%)")
    secs_var = sum(1 for s in sec_stats.values() if len(s['histos']) > 1)
    print(f"  sections with >1 histology (where histology can explain anything): {secs_var}/{nsec}")


if __name__ == "__main__":
    main()
