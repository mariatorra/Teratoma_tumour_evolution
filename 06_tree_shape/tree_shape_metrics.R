#!/usr/bin/env Rscript
# =============================================================================
# tree_shape_metrics.R
# -----------------------------------------------------------------------------
# Tree-shape metric engine: the size-matched tree-shape metrics that drive the
# cancer-likeness score. Pure definitions (no data are read here) so the figure
# code and the supporting tree-shape analyses can share one implementation.
#
# Defines:
#   constants   OUTGROUP, TARGET_N, N_REPS, MIN_TIPS, DROP_TIPS, metric3
#   metrics     trunk_fraction(tr), gamma_stat(tr), int_term_ratio(tr),
#               trunk_len_abs(tr), metrics_of(tr)
#
# Trunk fraction = truncal (clonal) branch length / mean root-to-tip distance
# over the real sample tips; all distances are SNVs. Metrics are computed on
# size-matched (TARGET_N-tip) subsamples by the caller.
#
# Requires: ape (Ntip, node.depth.edgelength). Load it before sourcing this file.
# Usage:    source("06_tree_shape/tree_shape_metrics.R")  # from the repo root,
#           or point to this file's path; then call the functions above.
# =============================================================================
OUTGROUP <- "Ancestral"; TARGET_N <- 5; N_REPS <- 100; MIN_TIPS <- 6
DROP_TIPS <- c("PD48838f_lo0041"); set.seed(7)

trunk_fraction <- function(tr) {
  root <- Ntip(tr) + 1L; kids <- tr$edge[tr$edge[, 1] == root, 2]
  anc <- match(OUTGROUP, tr$tip.label); tc <- if (!is.na(anc)) kids[kids != anc] else kids
  if (length(tc) != 1) return(0)
  stem  <- as.numeric(tr$edge.length[tr$edge[, 2] == tc])     # root -> MRCA stem (SNVs)
  tip_d <- node.depth.edgelength(tr)[seq_len(Ntip(tr))]       # root-to-tip SNVs per tip
  if (!is.na(anc)) tip_d <- tip_d[-anc]                       # exclude the outgroup tip
  denom <- mean(tip_d)                                        # mean root-to-tip (SNVs)
  if (!is.finite(denom) || denom == 0) return(NA_real_); stem / denom
}
gamma_stat <- function(tr) {
  d <- node.depth.edgelength(tr); internal <- sort(d[(Ntip(tr) + 1):length(d)])
  dd <- c(internal, max(d[1:Ntip(tr)])); g <- diff(dd); if (length(g) < 2) return(NA_real_)
  js <- 2:(length(g) + 1); Tsum <- sum(js * g)
  inner <- sum(vapply(2:length(g), function(i) sum(js[1:(i - 1)] * g[1:(i - 1)]), numeric(1)))
  den <- Tsum * sqrt(1 / (12 * (length(g) - 1))); if (!is.finite(den) || den == 0) return(NA_real_)
  v <- (inner / (length(g) - 1) - Tsum / 2) / den; if (is.finite(v)) v else NA_real_
}
int_term_ratio <- function(tr) {
  it <- tr$edge[, 2] <= Ntip(tr); term <- tr$edge.length[it]; intn <- tr$edge.length[!it]
  if (length(intn) == 0 || length(term) == 0) return(NA_real_)
  mt <- mean(term); if (!is.finite(mt) || mt == 0) return(NA_real_); mean(intn) / mt
}
trunk_len_abs <- function(tr) {
  root <- Ntip(tr) + 1L; kids <- tr$edge[tr$edge[, 1] == root, 2]
  anc <- match(OUTGROUP, tr$tip.label); tc <- if (!is.na(anc)) kids[kids != anc] else kids
  if (length(tc) != 1) return(0); as.numeric(tr$edge.length[tr$edge[, 2] == tc])
}
metric3 <- c("trunk_fraction", "gamma", "itr")
metrics_of <- function(tr) c(trunk_fraction = trunk_fraction(tr), gamma = gamma_stat(tr), itr = int_term_ratio(tr))
