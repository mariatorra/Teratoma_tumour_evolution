# 05_spatial_variance

Spatial vs histological variance partitioning and the restricted permutation test.

This folder builds the per‑microbiopsy‑pair distance table that the variance
partitioning + restricted‑permutation analysis uses (the analysis and its figure panels
are run in `figures/manuscript_figures.R`). It also contains the microbiopsy image
pipeline that turns NDP.view annotations into cut centroids.

| Script | Purpose |
|--------|---------|
| `build_pairs.py` | Trees + NDPA annotations + histology calls → pairwise **spatial** (µm) and **phylogenetic** (SNV, patristic) distances per microbiopsy pair, within each tissue piece (`pairs.csv`). |
| `distances_only.py` | NDPA annotations → microbiopsy cut **centroids** in microns (`centroids_all.csv`), independent of the whole‑slide images. |
| `teratoma_pipeline.py` | Library: NDPA parsing, polygon centroids, NDPI geometry, slide rendering. |
| `build_annotations.py` | Library: canonicalisation of annotation titles / microbiopsy ids. |
| `treetools.py` | Library: Newick parsing and topological / patristic tree distances. |

**Inputs** are set at the top of each runnable script (`build_pairs.py`,
`distances_only.py`) and must be pointed to locally‑obtained data; no data are
distributed in this repository. Phylogenetic distance is the patristic (branch‑length,
SNV) distance throughout.
