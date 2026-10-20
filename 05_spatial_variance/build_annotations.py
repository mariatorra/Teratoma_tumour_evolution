#!/usr/bin/env python3
"""
Build an annotation CSV (the file that drives figures + distance filtering) from
the DNA and RNA QC-pass lists.

For every cut annotated in the slide files it sets:
  include = 1 if the cut is on the DNA pass-list OR the RNA pass-list, else 0
  group   = 'both'  (on both lists)
            'DNA'    (DNA list only)
            'RNA'    (RNA list only)
            ''       (on neither -> dropped)
  color   = a fixed, readable colour per group (editable afterwards)
  label   = the short cut id (e.g. lo0002 / ro0004)

This works whether the DNA (lo) and RNA (ro) lists share cut ids or not: if a
cut id appears on both lists it becomes 'both'; otherwise it is DNA-only or
RNA-only. The join key is the cut id in the pass-list `--id-col` (default
sample_id) matched against the annotation `<title>` in the .ndpa files.

Usage:
    python3 build_annotations.py \
        --dna  histology_calls_dna.csv --rna histology_calls_rna.csv \
        --seqdir ../histology_annotations \
        --out  annotations_round2.csv
"""
import os
import re
import csv
import sys
import glob
import argparse

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import teratoma_pipeline as tp

GROUP_COLORS = {"both": "#E64B35", "DNA": "#3C5488", "RNA": "#00A087"}


def section_id(p):
    s = re.sub(r"\.ndpi$", "", os.path.basename(p))
    return re.sub(r"\s*-\s*\d{4}-\d{2}-\d{2}\s+\d{2}\.\d{2}\.\d{2}.*$", "", s).strip()


def ids(sample):
    biopsy = sample.split("_lo")[0].split("_ro")[0] if ("_lo" in sample or "_ro" in sample) else sample.split("_")[0]
    m = re.match(r"(PD\d+)", biopsy)
    return (m.group(1) if m else biopsy), biopsy


def expand_ids(title):
    """
    Expand a (possibly compound / annotated) NDPA title into the list of sample
    ids it represents. Handles:
      - free-text notes:            'PD48838d_ro0002 - looks a bit different' -> PD48838d_ro0002
      - verification suffixes:      'PD48838c_lo0002_jc27', '..._stacked'
      - multi-assay on one cut:     'PD48838g_lo0044/em0044' -> lo0044 + em0044
      - shorthand number lists:     'PD48838e_lo0032/33/34/43' -> lo0032, lo0033, ...
      - cross-sample pairs:         'PDaaaaa_ro0008/PDbbbbb_ro0012' -> both ids
    Returns a list of canonical 'PD…_<assay><4-digit>' ids.
    """
    # 'em' outlines mark the biopsy used for methylation, which is the SAME
    # physical microbiopsy as its WGS ('lo') counterpart. Methylation is not in
    # this manuscript, so normalise em#### -> lo#### and carry the cut under its
    # WGS (lo) identity for QC-matching, figures, and downstream analysis.
    wgs = lambda a: "lo" if a == "em" else a
    t = re.split(r"\s+-\s+", title.strip())[0]          # drop trailing note
    out, patient, assay = [], None, None
    for part in t.split("/"):
        p = re.sub(r"_(jc27|jc|stacked)$", "", part.strip())
        m = re.match(r"(PD\d+[a-z]*)_(lo|ro|em)0*(\d+)$", p)
        if m:
            patient, assay = m.group(1), wgs(m.group(2))
            out.append(f"{patient}_{assay}{int(m.group(3)):04d}")
            continue
        m = re.match(r"(lo|ro|em)0*(\d+)$", p)            # bare assay+number
        if m and patient:
            assay = wgs(m.group(1))
            out.append(f"{patient}_{assay}{int(m.group(2)):04d}")
            continue
        m = re.match(r"0*(\d+)$", p)                      # bare number (inherit patient+assay)
        if m and patient and assay:
            out.append(f"{patient}_{assay}{int(m.group(1)):04d}")
    return out


def dedupe_block_slides(files):
    """Drop duplicate 'reference' slides. A thin '_ref' slide (~5 µm, the first
    cut, kept for publication/pathology) RE-MARKS the same biopsies that are on
    the block's thicker LCM cut slide, so it is a duplicate. Different cut-range
    slides of a block (e.g. '_c1', '_c2-4', '_c5-7') are DISTINCT sections with
    different biopsies and are all kept.

    Rule per block (donor+tissue+block, e.g. 'PD57058a_b1'): if the block has any
    non-ref (cut) slide, drop the '_ref' slide(s) and keep the cut slide(s);
    keep a '_ref' slide only when it is the block's only slide (e.g. PD57058c_b1).
    Files with no block token are always kept.
    """
    import collections
    def block(f):
        m = re.search(r"(PD\d+[a-z])_b(\d+)", os.path.basename(f))
        return f"{m.group(1)}_b{m.group(2)}" if m else None
    def is_ref(f):
        return bool(re.search(r"ref", os.path.basename(f), re.I))
    by = collections.defaultdict(list)
    for f in files:
        by[block(f)].append(f)
    keep = []
    for k, fs in by.items():
        non_ref = [f for f in fs if not is_ref(f)]
        keep += (non_ref if (k is not None and non_ref) else fs)   # drop ref only if a cut slide exists
    return sorted(keep)


def load_idset(path, id_col):
    with open(path, newline="", encoding="latin1") as f:
        r = csv.DictReader(f)
        if id_col not in r.fieldnames:
            raise SystemExit(f"column '{id_col}' not in {path}; columns: {r.fieldnames[:6]}...")
        return set(row[id_col].strip() for row in r if row.get(id_col, "").strip())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dna", required=True)
    ap.add_argument("--rna", required=True)
    ap.add_argument("--seqdir", required=True, help="dir of *.ndpi.ndpa annotation files")
    ap.add_argument("--id-col", default="sample_id")
    ap.add_argument("--exclude", default="(?i)fig",
                    help="skip annotation files whose path matches this regex (default: figure-specific variants)")
    ap.add_argument("--out", default="annotations.csv")
    args = ap.parse_args()

    dna = load_idset(args.dna, args.id_col)
    rna = load_idset(args.rna, args.id_col)
    exclude = re.compile(args.exclude) if args.exclude else None

    rows, counts = [], {"both": 0, "DNA": 0, "RNA": 0, "drop": 0}
    matched_dna, matched_rna = set(), set()
    allf = [f for f in glob.glob(os.path.join(args.seqdir, "**", "*.ndpi.ndpa"), recursive=True)
            if not (exclude and exclude.search(f))]
    for ndpa in dedupe_block_slides(allf):
        ndpi = os.path.basename(ndpa[:-5])
        sec = section_id(ndpa[:-5])
        for c in tp.parse_ndpa(ndpa):
            s = c["sample"]
            expanded = expand_ids(s)
            dna_hit = [i for i in expanded if i in dna]
            rna_hit = [i for i in expanded if i in rna]
            indna, inrna = bool(dna_hit), bool(rna_hit)
            matched_dna.update(dna_hit)
            matched_rna.update(rna_hit)
            grp = "both" if (indna and inrna) else "DNA" if indna else "RNA" if inrna else ""
            inc = 1 if grp else 0
            counts["drop" if not grp else grp] += 1
            patient, biopsy = ids(s)
            label = (dna_hit + rna_hit + expanded + [c["short"]])[0].split("_")[-1]
            rows.append([sec, patient, biopsy, ndpi, s, inc, grp, GROUP_COLORS.get(grp, ""), label])

    with open(args.out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["section", "patient", "biopsy", "ndpi_file", "sample", "include", "group", "color", "label"])
        w.writerows(rows)

    print(f"wrote {args.out}: {len(rows)} cuts")
    print(f"  both={counts['both']}  DNA-only={counts['DNA']}  RNA-only={counts['RNA']}  dropped={counts['drop']}")
    print(f"  DNA list ids matched to annotations: {len(matched_dna)}/{len(dna)}")
    print(f"  RNA list ids matched to annotations: {len(matched_rna)}/{len(rna)}")
    miss_dna, miss_rna = len(dna) - len(matched_dna), len(rna) - len(matched_rna)
    if miss_dna or miss_rna:
        print(f"  NOTE: {miss_dna} DNA and {miss_rna} RNA pass-list ids have no slide annotation "
              f"(can't be drawn/measured).")


if __name__ == "__main__":
    main()
