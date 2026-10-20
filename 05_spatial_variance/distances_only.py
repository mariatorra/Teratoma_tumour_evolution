#!/usr/bin/env python3
"""
Distance analysis ONLY (no whole-slide images needed).

NDPA annotation coordinates are absolute slide positions in nanometres, so cut
centroids and all inter-cut distances are computed directly from the small
``*.ndpi.ndpa`` files in seconds, independent of the (large, slow) NDPI images.

Outputs (under output/)
    distances/<section>_distmatrix.csv   full pairwise matrix per section (µm)
    distances/<section>_heatmap.png      matrix heatmap (sections with >=2 cuts)
    tables/centroids_all.csv             every cut's centroid (µm, slide coords)
    tables/pairwise_long.csv             every within-section pair (µm)
    tables/distance_summary.csv          per-section min/median/mean/max (µm)

Distances are in microns, so their magnitudes are directly comparable across
tumours. Spatial distance is only defined WITHIN a physical section (cuts on
different sections live in different coordinate frames), so no cross-section
pairs are produced.
"""
import os
import re
import csv
import glob
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import teratoma_pipeline as tp
from build_annotations import expand_ids, dedupe_block_slides   # canonical id; 1 slide/block

# =============================================================================
# INPUT FILES - code-only repository; point these to your locally-obtained data.
# =============================================================================
SEQDIR    = "path/to/annotations"                 # NDP.view annotation files (*.ndpi.ndpa)
OVERRIDES = "path/to/position_overrides.csv"      # optional hand-curated collapsed positions
TABDIR    = "spatial_output"                       # centroids_all.csv is written here
DISTDIR   = "spatial_output/histology_distances"   # per-section distance matrices / heatmaps
OUTDIR    = DISTDIR


def section_id(p):
    s = re.sub(r"\.ndpi$", "", os.path.basename(p))
    return re.sub(r"\s*-\s*\d{4}-\d{2}-\d{2}\s+\d{2}\.\d{2}\.\d{2}.*$", "", s).strip()


def ids(sample):
    biopsy = sample.split("_lo")[0] if "_lo" in sample else sample.split("_")[0]
    m = re.match(r"(PD\d+)", biopsy)
    return (m.group(1) if m else biopsy), biopsy


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--annotations", default=None,
                    help="optional annotation CSV; cuts with include=0 (or absent) are dropped from distances")
    ap.add_argument("--seqdir", default=SEQDIR,
                    help="directory of *.ndpi.ndpa annotation files (e.g. the updated set)")
    ap.add_argument("--exclude", default=r"(?i)fig",
                    help="skip annotation files whose path matches this regex "
                         "(default drops figure-making variants, e.g. *_fig1, .../PD48838_figure2/*)")
    args = ap.parse_args()
    annot = tp.load_annotations(args.annotations)
    exclude = re.compile(args.exclude) if args.exclude else None

    override = {}                                # sample -> (x_um, y_um) hand-curated collapsed position
    if os.path.exists(OVERRIDES):
        for r in csv.DictReader(open(OVERRIDES)):
            override[r["sample"].strip()] = (float(r["x_um"]), float(r["y_um"]))

    os.makedirs(DISTDIR, exist_ok=True)
    os.makedirs(TABDIR, exist_ok=True)
    cent_rows, long_rows, summ_rows = [], [], []
    files = [f for f in glob.glob(os.path.join(args.seqdir, "**", "*.ndpi.ndpa"), recursive=True)
             if not (exclude and exclude.search(f))]
    for ndpa in dedupe_block_slides(files):      # one (most complete) slide per block
        sec = section_id(ndpa[:-5])
        cuts = tp.parse_ndpa(ndpa)
        if not cuts:
            continue
        patient, biopsy = ids(cuts[0]["sample"])
        if annot:                                # apply QC keep-list
            cuts, _ = tp.resolve_style(cuts, annot)
        for c in cuts:                           # key by canonical WGS id (em->lo, drop _jc27)
            ex = expand_ids(c["sample"])
            if ex:
                c["sample"] = ex[0]
            if c["sample"] in override:          # hand-curated collapsed position (µm -> nm)
                ox, oy = override[c["sample"]]
                c["centroid_nm"] = (ox * 1e3, oy * 1e3)
        cent = tp.centroids_um(cuts)            # (sample, x_um, y_um); include-filtered
        names, D = tp.pairwise_matrix(cent)

        with open(os.path.join(DISTDIR, f"{sec}_distmatrix.csv"), "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow([""] + names)
            for i, nm in enumerate(names):
                w.writerow([nm] + [f"{D[i, j]:.1f}" for j in range(len(names))])

        for i in range(len(names)):
            s, x, y = cent[i]
            cent_rows.append([sec, patient, biopsy, s, f"{x:.1f}", f"{y:.1f}"])
            for j in range(i + 1, len(names)):
                long_rows.append([sec, patient, biopsy, names[i], names[j], f"{D[i, j]:.1f}"])

        if len(names) >= 2:
            iu = np.triu_indices(len(names), 1)
            vals = D[iu]
            summ_rows.append([sec, patient, biopsy, len(names),
                              f"{vals.min():.1f}", f"{np.median(vals):.1f}",
                              f"{vals.mean():.1f}", f"{vals.max():.1f}"])
            fig, ax = plt.subplots(figsize=(0.6 + 0.45 * len(names), 0.6 + 0.45 * len(names)))
            im = ax.imshow(D, cmap="viridis")
            sh = [n.split("_")[-1] for n in names]
            ax.set_xticks(range(len(names))); ax.set_xticklabels(sh, rotation=90, fontsize=7)
            ax.set_yticks(range(len(names))); ax.set_yticklabels(sh, fontsize=7)
            cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04); cb.set_label("distance (µm)")
            ax.set_title(f"{biopsy} ({sec})  inter-cut distance (µm)", fontsize=9)
            fig.tight_layout(); fig.savefig(os.path.join(DISTDIR, f"{sec}_heatmap.png"), dpi=170)
            plt.close(fig)
        else:
            summ_rows.append([sec, patient, biopsy, len(names), "", "", "", ""])

    with open(os.path.join(TABDIR, "centroids_all.csv"), "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["section", "patient", "biopsy", "sample", "x_um", "y_um"]); w.writerows(cent_rows)
    with open(os.path.join(TABDIR, "pairwise_long.csv"), "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["section", "patient", "biopsy", "sampleA", "sampleB", "distance_um"]); w.writerows(long_rows)
    with open(os.path.join(TABDIR, "distance_summary.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["section", "patient", "biopsy", "n_cuts", "min_um", "median_um", "mean_um", "max_um"])
        w.writerows(summ_rows)
    print(f"distances: {len(summ_rows)} sections, {len(cent_rows)} cuts, {len(long_rows)} pairs")


if __name__ == "__main__":
    main()
