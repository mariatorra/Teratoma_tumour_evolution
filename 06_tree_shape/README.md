# 06_tree_shape

Size‑matched tree‑shape metrics and the cancer‑likeness score.

The tree‑shape metric definitions live here, in `tree_shape_metrics.R`. The main‑figure
script (`figures/manuscript_figures.R`) sources that file, so the figure code and the
supporting analyses below share one implementation of the metrics. The pooled‑reference
cancer‑likeness z‑score itself is assembled from these metrics in
`figures/manuscript_figures.R`.

| Script | Purpose |
|--------|---------|
| `tree_shape_metrics.R` | The tree‑shape metric engine: constants and metric definitions (trunk fraction, Pybus‑Harvey gamma, internal/terminal branch‑length ratio, absolute truncal length). Pure functions — reads no data; sourced by `figures/manuscript_figures.R`. |
| `primary_vs_relapse_topology.R` | Cancer‑likeness by group — Developmental, Primary teratoma, Relapse teratoma, Malignant GCT — with pairwise tests, resolving the teratoma cohort into primary vs relapse units. |

Trunk fraction is the truncal (clonal) branch length divided by the **mean root‑to‑tip
distance** over the real sample tips; all distances are SNVs. Metrics are computed on
size‑matched (`TARGET_N`‑tip) subsamples.

**Inputs** are set at the top of each script and must be pointed to locally‑obtained
data; no data are distributed in this repository.
