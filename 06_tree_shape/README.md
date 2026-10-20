# 06_tree_shape

Size‑matched tree‑shape metrics and the cancer‑likeness score.

The core tree‑shape metrics (trunk fraction, Pybus‑Harvey gamma, internal/terminal
branch‑length ratio) and the pooled‑reference cancer‑likeness z‑score that drive the main
figure are computed in `figures/manuscript_figures.R`. This folder holds the supporting
tree‑shape analyses.

| Script | Purpose |
|--------|---------|
| `metric_method_comparison.R` | The three tree‑shape metrics and the cancer‑likeness score under three outgroup/trunk handlings (outgroup kept / outgroup removed / outgroup + trunk removed), with per‑panel Kruskal‑Wallis and pairwise tests — a robustness check that the cohort ordering (Developmental < Teratoma < Malignant GCT) is not an artefact of the metric definition. |
| `primary_vs_relapse_topology.R` | Cancer‑likeness by group — Developmental, Primary teratoma, Relapse teratoma, Malignant GCT — with pairwise tests, resolving the teratoma cohort into primary vs relapse units. |

Trunk fraction is the truncal (clonal) branch length divided by the **mean root‑to‑tip
distance** over the real sample tips; all distances are SNVs. Metrics are computed on
size‑matched (`TARGET_N`‑tip) subsamples.

**Inputs** are set at the top of each script and must be pointed to locally‑obtained
data; no data are distributed in this repository.
