#!/usr/bin/env Rscript
# =============================================================================
# primary_vs_relapse_topology.R
# -----------------------------------------------------------------------------
# Dedicated analysis of tree-topology / cancer-likeness in PRIMARY vs RELAPSE
# teratoma, kept separate from the main manuscript figures.
#
# STEP 1 (this file): cancer-likeness score across four groups
#   Developmental | Primary teratoma | Relapse teratoma | GCT
# with an omnibus Kruskal-Wallis test and BH-adjusted pairwise Wilcoxon post-hoc.
#
# The scoring pipeline (metrics, size-matched subsampling, reference z-scoring)
# is IDENTICAL to manuscript_figures.R, so scores are directly comparable. The
# only change is that the teratoma cohort is split into Primary vs Relapse using
# the relapse (_R) flag from the paper id map (PAPER_ID_MAP).
#
# Run:  Rscript primary_vs_relapse_topology.R
#       (needs ape, dplyr, ggplot2)
# =============================================================================

suppressPackageStartupMessages({
  library(ape); library(dplyr); library(tidyr); library(ggplot2)
})

## ---- paths ------------------------------------------------------------------
# ---- INPUT FILES (code-only repo; point to your locally-obtained data) ----
CENTROIDS   <- "path/to/centroids_all.csv"             # microbiopsy centroids, microns
COORENS_DIR <- "path/to/reference_trees/coorens2021"   # developmental reference trees (*.tree)
OLIVER_DIR  <- "path/to/reference_trees/oliver2022"    # malignant GCT reference trees (*.tree)
TERA_GLOB   <- "path/to/rooted_trees/PD*/PD*_snv_tree_with_branch_length.tree"  # teratoma SNV trees
PAPER_ID_MAP <- "path/to/paper_id_map.csv"             # PD id -> paper id (+ relapse _R flag)
OUTDIR      <- "primary_vs_relapse_output"
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

## ---- analysis parameters (match manuscript_figures.R) -----------------------
OUTGROUP <- "Ancestral"; TARGET_N <- 5; N_REPS <- 100; MIN_TIPS <- 6
DROP_TIPS <- c("PD48838f_lo0041")
set.seed(7)

## ---- paper-facing names + relapse flag (the paper id map (PAPER_ID_MAP)) ------------
.pmap <- tryCatch(read.csv(PAPER_ID_MAP, stringsAsFactors = FALSE),
                  error = function(e) data.frame(level = character(), id = character(), paper_id = character()))
.BIO <- setNames(.pmap$paper_id[.pmap$level == "biopsy"],  .pmap$id[.pmap$level == "biopsy"])
.PAT <- setNames(.pmap$paper_id[.pmap$level == "patient"], .pmap$id[.pmap$level == "patient"])
pn <- function(x) vapply(as.character(x), function(s) {
  m <- regmatches(s, regexpr("PD[0-9]+[a-z]", s))
  if (length(m) && m %in% names(.BIO)) sub(m, .BIO[[m]], s, fixed = TRUE) else s
}, character(1), USE.NAMES = FALSE)
# teratoma relapse unit: its paper biopsy name ends in _R (piece suffix _pN stripped first)
is_relapse <- function(label) grepl("_R$", pn(sub("_p[0-9]+$", "", as.character(label))))

## ---- tree-shape metrics (identical to manuscript_figures.R) -----------------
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
metric3    <- c("trunk_fraction", "gamma", "itr")
metrics_of <- function(tr) c(trunk_fraction = trunk_fraction(tr), gamma = gamma_stat(tr), itr = int_term_ratio(tr))
# absolute truncal length (SNVs on the shared root->MRCA stem), non-subsampled
trunk_len_abs <- function(tr) {
  root <- Ntip(tr) + 1L; kids <- tr$edge[tr$edge[, 1] == root, 2]
  anc <- match(OUTGROUP, tr$tip.label); tc <- if (!is.na(anc)) kids[kids != anc] else kids
  if (length(tc) != 1) return(0); as.numeric(tr$edge.length[tr$edge[, 2] == tc])
}

read_one <- function(path) {
  tr <- read.tree(path); drop <- intersect(DROP_TIPS, tr$tip.label)
  if (length(drop)) tr <- drop.tip(tr, drop)
  tr <- multi2di(tr); tr$edge.length[!is.finite(tr$edge.length)] <- 0; tr
}
load_cohort <- function(paths, cohort, label_fun) {
  out <- list()
  for (p in paths) {
    tr <- tryCatch(read_one(p), error = function(e) NULL); if (is.null(tr)) next
    if (sum(tr$tip.label != OUTGROUP) >= MIN_TIPS)
      out[[length(out) + 1]] <- list(cohort = cohort, label = label_fun(p), tree = tr)
  }
  out
}
coorens_group <- function(l) if (grepl("^PD[0-9]+$", l)) "coorens_panbody" else "coorens_organ"

## ---- load trees; group teratomas into per-BIOPSY subtrees -------------------
teratoma <- load_cohort(Sys.glob(TERA_GLOB), "teratoma", \(p) sub("_snv_.*$", "", basename(p)))
coorens  <- load_cohort(list.files(COORENS_DIR, "\\.tree$", full.names = TRUE), "coorens", \(p) sub("\\.tree$", "", basename(p)))
oliver   <- load_cohort(list.files(OLIVER_DIR,  "\\.tree$", full.names = TRUE), "oliver",  \(p) sub("\\.tree$", "", basename(p)))
trees0 <- c(teratoma, coorens, oliver)
for (i in seq_along(trees0)) if (trees0[[i]]$cohort == "coorens") trees0[[i]]$cohort <- coorens_group(trees0[[i]]$label)

# Teratoma units are grouped by BIOPSY (letter-suffixed PD id, e.g. PD48838a),
# pooling microbiopsies ACROSS sections; a biopsy is kept at >= MIN_TIPS total.
# (Matches manuscript_figures.R; still excludes IT12/IT13, whose biopsies are <6.)
biopsy_of <- function(tip) sub("^(PD[0-9]+[a-z]).*$", "\\1", tip)
split_into_biopsies <- function(entry) {
  real <- setdiff(entry$tree$tip.label, OUTGROUP)
  bb <- split(real, biopsy_of(real)); bb <- bb[grepl("^PD[0-9]+[a-z]$", names(bb))]
  out <- list()
  for (b in names(bb)) {
    tips <- bb[[b]]; if (length(tips) < MIN_TIPS) next
    keep <- if (OUTGROUP %in% entry$tree$tip.label) c(tips, OUTGROUP) else tips
    out[[length(out) + 1]] <- list(cohort = "teratoma", label = b, tree = keep.tip(entry$tree, keep))
  }
  out
}
tera_pieces <- unlist(lapply(Filter(function(e) e$cohort == "teratoma", trees0), split_into_biopsies), recursive = FALSE)
trees <- c(Filter(function(e) e$cohort != "teratoma", trees0), tera_pieces)

## ---- size-matched subsampling -> per-unit cancer-likeness score -------------
subsample_tree <- function(entry) {
  tr <- entry$tree; real <- setdiff(tr$tip.label, OUTGROUP); keep_anc <- OUTGROUP %in% tr$tip.label
  do.call(rbind, lapply(seq_len(N_REPS), function(r) {
    keep <- sample(real, TARGET_N); if (keep_anc) keep <- c(keep, OUTGROUP)
    data.frame(cohort = entry$cohort, label = entry$label, t(metrics_of(keep.tip(tr, keep))))
  }))
}
metrics <- do.call(rbind, lapply(trees, subsample_tree))

# reference scaling anchored on the pooled reference replicates (developmental + GCT)
DEV     <- c("coorens_organ", "coorens_panbody")
ref_rep <- metrics[metrics$cohort %in% c(DEV, "oliver"), ]
ref_mu  <- vapply(metric3, function(k) mean(ref_rep[[k]], na.rm = TRUE), numeric(1))
ref_sd  <- vapply(metric3, function(k) sd(ref_rep[[k]],   na.rm = TRUE), numeric(1))
comp <- metrics |>
  mutate(z_tf = (trunk_fraction - ref_mu["trunk_fraction"]) / ref_sd["trunk_fraction"],
         z_g  = (gamma          - ref_mu["gamma"])          / ref_sd["gamma"],
         z_i  = (itr            - ref_mu["itr"])            / ref_sd["itr"],
         cancerness = rowMeans(cbind(z_tf, z_g, z_i), na.rm = TRUE))
spec <- comp |>
  group_by(cohort, label) |>
  summarise(score = median(cancerness, na.rm = TRUE),
            lo   = quantile(cancerness, .25,  na.rm = TRUE),   # IQR
            hi   = quantile(cancerness, .75,  na.rm = TRUE),
            lo95 = quantile(cancerness, .025, na.rm = TRUE),   # 95% subsample interval (CI)
            hi95 = quantile(cancerness, .975, na.rm = TRUE), .groups = "drop")

## ---- assign the four groups -------------------------------------------------
GRP_ORDER <- c("Developmental", "Primary teratoma", "Relapse teratoma", "Malignant GCT")
assign_group <- function(cohort, label) {
  ifelse(cohort %in% DEV, "Developmental",
  ifelse(cohort == "oliver", "Malignant GCT",
  ifelse(is_relapse(label), "Relapse teratoma", "Primary teratoma")))
}
PAL4 <- c("Developmental"    = "#1B9E77",   # green
          "Primary teratoma" = "#3C5488",   # blue
          "Relapse teratoma" = "#9970AB",   # purple
          "Malignant GCT"    = "#D95F02")   # orange
star <- function(p) as.character(cut(p, c(-Inf, .001, .01, .05, Inf), c("***", "**", "*", "ns")))

spec <- spec |>
  mutate(group = factor(assign_group(cohort, label), levels = GRP_ORDER), unit = pn(label)) |>
  filter(is.finite(score))

# per-unit median shape metrics (size-matched) and absolute truncal length
tree_med <- metrics |>
  group_by(cohort, label) |>
  summarise(across(all_of(metric3), \(x) median(x, na.rm = TRUE)), .groups = "drop") |>
  mutate(group = factor(assign_group(cohort, label), levels = GRP_ORDER), unit = pn(label))
trunk_abs <- do.call(rbind, lapply(trees, function(e)
  data.frame(cohort = e$cohort, label = e$label, trunk_len = trunk_len_abs(e$tree)))) |>
  mutate(group = factor(assign_group(cohort, label), levels = GRP_ORDER), unit = pn(label)) |>
  filter(is.finite(trunk_len))

cat("\nGroup sizes (n units):\n"); print(table(spec$group))

## ---- reusable helpers: tests, brackets, saving, shared theme ----------------
save_two <- function(pl, name, w, h) {
  ggsave(file.path(OUTDIR, paste0(name, ".pdf")), pl, width = w, height = h,
         device = if (isTRUE(capabilities("cairo"))) cairo_pdf else grDevices::pdf, bg = "white")
  ggsave(file.path(OUTDIR, paste0(name, ".png")), pl, width = w, height = h, dpi = 300, bg = "white")
}
# Kruskal-Wallis omnibus + BH-adjusted pairwise Wilcoxon on `value` by group
group_test <- function(df, value, grp = "group") {
  d  <- df[is.finite(df[[value]]), ]
  kw <- kruskal.test(reformulate(grp, value), data = d)
  pw <- suppressWarnings(pairwise.wilcox.test(d[[value]], d[[grp]], p.adjust.method = "BH"))
  tbl <- as.data.frame(as.table(pw$p.value)) |> setNames(c("group1", "group2", "p_adj")) |>
    filter(!is.na(p_adj)) |> arrange(p_adj) |> mutate(signif = star(p_adj))
  list(kw = kw, tbl = tbl)
}
# significance-bracket coordinates (linear axis) for pairs with BH p < 0.05
bracket_df <- function(value, grp, gap = 0.10) {
  grp  <- factor(as.character(grp), levels = GRP_ORDER)
  xpos <- setNames(seq_along(GRP_ORDER), GRP_ORDER)
  pw   <- suppressWarnings(pairwise.wilcox.test(value, grp, p.adjust.method = "BH"))
  d <- as.data.frame(as.table(pw$p.value)) |> setNames(c("g1", "g2", "p"))
  d <- d[!is.na(d$p) & d$p < 0.05, , drop = FALSE]
  rng <- range(value, na.rm = TRUE); span <- diff(rng); if (!is.finite(span) || span == 0) span <- 1
  if (nrow(d)) {
    d$x <- xpos[as.character(d$g1)]; d$xend <- xpos[as.character(d$g2)]
    d <- d[order(abs(d$xend - d$x), pmin(d$x, d$xend)), ]
    d$step <- seq_len(nrow(d)); d$y <- rng[2] + gap * span * d$step
    d$xmid <- (d$x + d$xend) / 2; d$lab <- star(d$p)
  } else { d$x <- d$xend <- d$step <- d$y <- d$xmid <- numeric(0); d$lab <- character(0) }
  d
}
theme_pvr <- theme_bw(base_size = 15, base_family = "Arial") +
  theme(axis.title = element_text(size = 16, face = "bold"),
        axis.text  = element_text(colour = "black", size = 13),
        axis.text.x = element_text(angle = 0, hjust = 0.5),
        strip.text = element_text(size = 15, face = "bold"),
        panel.grid.minor = element_blank(), legend.position = "none")
update_geom_defaults("text",  list(family = "Arial"))   # Arial on geom text/label layers too
update_geom_defaults("label", list(family = "Arial"))
n_rel <- sum(spec$group == "Relapse teratoma")

## ---- (1) cancer-likeness boxplot across the four groups ---------------------
t_cl <- group_test(spec, "score")
cat(sprintf("\n[cancer-likeness]  Kruskal-Wallis p = %.4g\n", t_cl$kw$p.value)); print(t_cl$tbl, row.names = FALSE)
brk <- bracket_df(spec$score, spec$group)
pBox <- ggplot(spec, aes(group, score, fill = group)) +
  geom_boxplot(outlier.shape = NA, alpha = .40, width = .62) +
  geom_jitter(shape = 21, colour = "grey25", width = .12, size = 1.8, alpha = .85) +
  scale_fill_manual(values = PAL4) +
  scale_x_discrete(labels = c("Developmental" = "Dev", "Primary teratoma" = "Primary\nteratoma",
                              "Relapse teratoma" = "Relapse\nteratoma", "Malignant GCT" = "Malignant\nGCT")) +   # shorten/wrap to avoid clash
  scale_y_continuous(expand = expansion(mult = c(0.04, 0.06))) +   # brackets are in-range; minimal top padding
  labs(x = NULL, y = "Cancer-likeness score"#,
       #title = "Cancer-likeness by group",
       #subtitle = sprintf("Kruskal-Wallis p = %.3g; brackets = BH pairwise Wilcoxon (n_relapse = %d)", t_cl$kw$p.value, n_rel)
       ) +
  theme_pvr + theme(axis.title.y = element_text(size = 20, face = "bold"),
                    axis.text.x = element_text(size = 18), axis.text.y = element_text(size = 19))
if (nrow(brk)) pBox <- pBox +
  geom_segment(data = brk, aes(x = x, xend = xend, y = y, yend = y), inherit.aes = FALSE, linewidth = 0.4, colour = "grey20") +
  geom_text(data = brk, aes(x = xmid, y = y, label = lab), inherit.aes = FALSE, vjust = -0.25, size = 4.6, fontface = "bold")
# height matched to Fig 3 panels a/b (topo_A, topo_C) so equal-height placement
# in the assembled figure yields identical text sizes across a-c
save_two(pBox, "cancerlikeness_by_group_boxplot", 6.0, 4.8)

## ---- (2) per-specimen DOT PLOT of cancer-likeness with 95% interval ---------
spec_dot <- spec |> arrange(group, score) |> mutate(unit_f = factor(unit, levels = unit))
pDot <- ggplot(spec_dot, aes(score, unit_f, colour = group)) +
  geom_vline(xintercept = 0, linetype = 3, colour = "grey70") +
  geom_errorbarh(aes(xmin = lo95, xmax = hi95), height = 0, linewidth = 0.6, alpha = 0.85) +
  geom_point(size = 2.4) +
  scale_colour_manual(values = PAL4, name = NULL) +
  labs(x = "Cancer-likeness score  (median ± 95% subsample interval)", y = NULL,
       title = "Per-specimen cancer-likeness across the four groups") +
  theme_bw(base_size = 15, base_family = "Arial") +
  theme(axis.title = element_text(size = 16, face = "bold"),
        axis.text.y = element_text(size = 10), axis.text.x = element_text(size = 13),
        legend.text = element_text(size = 12),
        panel.grid.minor = element_blank(), legend.position = "top")
save_two(pDot, "cancerlikeness_dotplot_by_specimen", 8, 9)

## ---- (3) shape metrics (trunk fraction, gamma, internal/terminal) ----------
METRIC_LABS <- c(trunk_fraction = "Trunk fraction", gamma = "Gamma (Pybus-Harvey)", itr = "Internal / terminal")
metric_long <- tree_med |>
  pivot_longer(all_of(metric3), names_to = "metric", values_to = "value") |>
  filter(is.finite(value)) |>
  mutate(Metric = factor(METRIC_LABS[metric], METRIC_LABS))
metric_pw <- bind_rows(lapply(metric3, function(m) {
  tt <- group_test(dplyr::filter(metric_long, metric == m), "value"); tt$tbl$metric <- m
  cat(sprintf("\n[%s]  Kruskal-Wallis p = %.4g\n", METRIC_LABS[m], tt$kw$p.value)); tt$tbl
}))
brk_metric <- bind_rows(lapply(metric3, function(m) {
  d <- dplyr::filter(metric_long, metric == m); b <- bracket_df(d$value, d$group)
  if (nrow(b)) b$Metric <- factor(METRIC_LABS[m], METRIC_LABS)
  b
}))
pMet <- ggplot(metric_long, aes(group, value, fill = group)) +
  geom_boxplot(outlier.shape = NA, alpha = .45, width = .62) +
  geom_jitter(shape = 21, colour = "grey25", width = .12, size = 1.2, alpha = .8) +
  facet_wrap(~Metric, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = PAL4) +
  scale_x_discrete(labels = c("Developmental"    = "Developmental",
                              "Primary teratoma" = "Primary\nteratoma",
                              "Relapse teratoma" = "Relapse\nteratoma",
                              "Malignant GCT"    = "Malignant\nGCT")) +
  scale_y_continuous(expand = expansion(mult = c(0.04, 0.18))) +
  labs(x = NULL, y = "Size-matched value (5 tips)", title = "Tree-shape metrics across the four groups") +
  theme_pvr + theme(axis.text.x = element_text(size = 11))
if (nrow(brk_metric)) pMet <- pMet +
  geom_segment(data = brk_metric, aes(x = x, xend = xend, y = y, yend = y), inherit.aes = FALSE, linewidth = 0.4, colour = "grey20") +
  geom_text(data = brk_metric, aes(x = xmid, y = y, label = lab), inherit.aes = FALSE, vjust = -0.15, size = 4.1, fontface = "bold")
save_two(pMet, "shape_metrics_by_group", 12.5, 5)

## ---- (4) absolute truncal length across the four groups --------------------
t_tl <- group_test(trunk_abs, "trunk_len")
cat(sprintf("\n[truncal length]  Kruskal-Wallis p = %.4g\n", t_tl$kw$p.value)); print(t_tl$tbl, row.names = FALSE)
xpos_tl <- setNames(seq_along(GRP_ORDER), GRP_ORDER)
brk_tl <- t_tl$tbl |> filter(p_adj < 0.05) |>
  mutate(x = xpos_tl[as.character(group1)], xend = xpos_tl[as.character(group2)]) |>
  arrange(abs(xend - x), pmin(x, xend)) |>
  mutate(step = row_number(), y = expm1(log1p(max(trunk_abs$trunk_len, na.rm = TRUE)) + 0.75 * step),
         xmid = (x + xend) / 2, lab = star(p_adj))
pTL <- ggplot(trunk_abs, aes(group, trunk_len, fill = group)) +
  geom_boxplot(outlier.shape = NA, alpha = .45, width = .6) +
  geom_jitter(shape = 21, colour = "grey25", width = .12, size = 1.5, alpha = .8) +
  scale_fill_manual(values = PAL4) +
  scale_y_continuous(trans = "log1p", breaks = c(0, 10, 30, 100, 300, 1000, 3000),
                     expand = expansion(mult = c(0.02, 0.16 + 0.14 * nrow(brk_tl)))) +
  labs(x = NULL, y = "Truncal length (SNVs, log1p)", title = "Absolute truncal length across the four groups",
       subtitle = sprintf("Kruskal-Wallis p = %.3g", t_tl$kw$p.value)) +
  theme_pvr
if (nrow(brk_tl)) pTL <- pTL +
  geom_segment(data = brk_tl, aes(x = x, xend = xend, y = y, yend = y), inherit.aes = FALSE, linewidth = 0.4, colour = "grey20") +
  geom_text(data = brk_tl, aes(x = xmid, y = y, label = lab), inherit.aes = FALSE, vjust = -0.5, size = 4.6, fontface = "bold")
save_two(pTL, "truncal_length_by_group", 7.5, 5.5)

## ---- save the underlying tables ---------------------------------------------
write.csv(spec[order(spec$group, spec$score), c("unit", "label", "cohort", "group", "score", "lo", "hi", "lo95", "hi95")],
          file.path(OUTDIR, "cancerlikeness_scores_by_unit.csv"), row.names = FALSE)
write.csv(t_cl$tbl, file.path(OUTDIR, "cancerlikeness_pairwise_BH.csv"), row.names = FALSE)
write.csv(tree_med[order(tree_med$group), c("unit", "label", "cohort", "group", metric3)],
          file.path(OUTDIR, "shape_metrics_by_unit.csv"), row.names = FALSE)
write.csv(metric_pw[, c("metric", "group1", "group2", "p_adj", "signif")],
          file.path(OUTDIR, "shape_metrics_pairwise_BH.csv"), row.names = FALSE)
write.csv(trunk_abs[order(trunk_abs$group), c("unit", "label", "cohort", "group", "trunk_len")],
          file.path(OUTDIR, "truncal_length_by_unit.csv"), row.names = FALSE)
write.csv(t_tl$tbl, file.path(OUTDIR, "truncal_length_pairwise_BH.csv"), row.names = FALSE)

cat("\nWrote plots + tables to", OUTDIR, "\n")
