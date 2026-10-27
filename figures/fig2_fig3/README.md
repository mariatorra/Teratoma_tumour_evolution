# figures

Code to generate the teratoma spatial / tree‑shape figure panels.

| Script | Figure(s) |
|--------|-----------|
| `fig2a_index_tree.Rmd` | Figure 2a — phylogenetic tree of the index case. |
| `manuscript_figures.R` | Main tree‑shape / cancer‑likeness figure (Figure 3: cancer‑likeness spectrum, truncal length, gradient trees), the spatial panels of Figure 2 (spatial vs histology, variance partition) and the spatial + tree‑shape supplementary figures (Supplementary Figures 9–10: per‑section coefficients, restricted‑permutation null, three shape metrics, cancer‑likeness per unit, truncal length with CI, primary vs relapse, burden, declustering). Also produces panels not used in the manuscript (example trees, reference comparison, cross‑section dispersion). |
| `export_panels.R` | Sources `manuscript_figures.R` and re‑exports each panel individually (PDF/PNG/SVG) for assembly. Run this to produce both the composites and the panels. |
| `palettes.R` | Shared colour palettes. |
| `histology_stacks.py` | Figure 2b — histology annotation stacks for the index case (**requires the `.ndpi` whole‑slide images**). |
| `build_supp_figure.py` | Supplementary Figure 1 — histology + microbiopsy distance‑matrix figure (**requires the `.ndpi` whole‑slide images**). |

**Inputs** are set at the top of each script and must be pointed to locally‑obtained
data. `manuscript_figures.R` also sources the tree‑shape metric engine
`06_tree_shape/tree_shape_metrics.R` (path set by `TREE_SHAPE_METRICS_R` at the top of
the script; the default assumes it is run from `figures/fig2_fig3/`). The phylogeny/spatial/tree‑shape
panels build from trees + the distance tables produced in `05_spatial_variance/`. The two histology scripts import
`teratoma_pipeline` from `05_spatial_variance/` and additionally require the whole‑slide
`.ndpi` images (available under managed access; see the repository root README). Some
figures were edited in external vector‑graphics software after R.
