#!/usr/bin/env Rscript
# =============================================================================
# manuscript_figures.R
# -----------------------------------------------------------------------------
# MAIN figure  = teratoma tree topology (dev <-> cancer):
#                A cancer-likeness spectrum (+ omnibus test)
#                B three shape metrics (+ per-metric omnibus test)
#                C truncal length as a molecular-clock proxy (+ cross-cohort test)
# SUPP FIG 1    = spatial vs histology (PD48838 + generalisation)
# SUPP FIG 2    = teratoma-topology support + confounder/robustness tests
#
# Run:  Rscript manuscript_figures.R      (needs ape, dplyr, tidyr, ggplot2, patchwork)
# =============================================================================

suppressPackageStartupMessages({
  library(ape); library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
})

## ---- INPUT FILES --------------------------------------------------------------
## This repository contains code only; no data are distributed here. Point each path
## below to your locally-obtained data (see the Methods section of the manuscript, and
## the upstream scripts in 05_spatial_variance/ that produce pairs.csv / centroids).
PAIRS_PD    <- "path/to/pairs.csv"            # spatial + phylogenetic pairwise distances (all tumours; produced by 05_spatial_variance/build_pairs.py)
CENTROIDS   <- "path/to/centroids_all.csv"    # microbiopsy centroids, microns (05_spatial_variance/distances_only.py)
COORENS_DIR <- "path/to/reference_trees/coorens2021"   # developmental reference trees (*.tree)
OLIVER_DIR  <- "path/to/reference_trees/oliver2022"    # malignant GCT reference trees (*.tree)
TERA_GLOB   <- "path/to/rooted_trees/PD*/PD*_snv_tree_with_branch_length.tree"  # teratoma SNV trees
PAPER_ID_MAP <- "path/to/paper_id_map.csv"    # PD id -> paper id (display labels only)
OUTDIR      <- "figures_output"               # directory to write figures into
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

## ---- shared style -----------------------------------------------------------
PAL_ROLE   <- c(Spatial = "#3C5488", Histology = "#E64B35", Shared = "grey70")
PAL_HISTO  <- c("Same histology" = "grey45", "Different histology" = "#E64B35")
# colourblind-safe cohort colours: developmental (green), teratoma (blue), GCT (orange)
COL_DEV <- "#1B9E77"; COL_TER <- "#3C5488"; COL_GCT <- "#D95F02"
PAL_COHORT <- c("Developmental" = COL_DEV, "Teratoma" = COL_TER, "Malignant GCT" = COL_GCT)
# gradient poles for the tree-gradient figure: blue -> vermillion (Okabe-Ito),
# safe for red-green colourblind readers (avoids the green<->orange confusion)
GRAD_LO <- "#0072B2"; GRAD_HI <- "#D55E00"
PAL_STAGE  <- c(Primary = "#3C5488", Relapse = "#D1495B")
theme_pub <- theme_bw(base_size = 15, base_family = "Arial") +
  theme(axis.title = element_text(face = "bold"),
        axis.text  = element_text(colour = "black"),
        plot.title = element_blank(), plot.subtitle = element_blank(),
        plot.tag   = element_text(face = "bold", size = 18),
        panel.grid.minor = element_blank(),
        legend.position = "top")
theme_set(theme_pub)
# Arial everywhere, including geom text/label layers (they don't inherit the theme family)
update_geom_defaults("text",  list(family = "Arial"))
update_geom_defaults("label", list(family = "Arial"))

## ---- paper-facing sample names (from PAPER_ID_MAP) ----------------------
# rename internal PD ids to the manuscript names for DISPLAY only (data keys stay
# PD ids). pn(): biopsy token PD48838e -> IT_index_biopsy04; ppat(): PD48838 -> IT_index.
.pmap <- tryCatch(read.csv(PAPER_ID_MAP, stringsAsFactors = FALSE),
                  error = function(e) data.frame(level = character(), id = character(), paper_id = character()))
.BIO <- setNames(.pmap$paper_id[.pmap$level == "biopsy"],  .pmap$id[.pmap$level == "biopsy"])
.PAT <- setNames(.pmap$paper_id[.pmap$level == "patient"], .pmap$id[.pmap$level == "patient"])
pn <- function(x) vapply(as.character(x), function(s) {
  m <- regmatches(s, regexpr("PD[0-9]+[a-z]", s))
  if (length(m) && m %in% names(.BIO)) sub(m, .BIO[[m]], s, fixed = TRUE) else s
}, character(1), USE.NAMES = FALSE)
ppat <- function(x) vapply(as.character(x), function(s) if (s %in% names(.PAT)) .PAT[[s]] else s,
                           character(1), USE.NAMES = FALSE)

p_upper <- function(o, n) (1 + sum(n >= o)) / (1 + length(n))
star    <- function(p) as.character(cut(p, c(-Inf, .001, .01, .05, Inf), c("***", "**", "*", "ns")))

# =============================================================================
# PART 1  spatial vs histology  (PD48838 index case)
# =============================================================================
N_PERM <- 9999

# ---- permutation caching -----------------------------------------------------
# The spatial permutation tests are the only slow step (a few minutes). Their null
# distributions are cached to perm_cache.rds and REUSED on later runs. They are
# recomputed automatically when the cache is missing or the pair data changed, and
# on demand when you force it, via any of:
#     Rscript manuscript_figures.R --rerun-perm
#     Rscript export_panels.R --rerun-perm
#     RERUN_PERM=1 Rscript manuscript_figures.R
#     options(rerun_perm = TRUE)   # before source()
# NOTE: the cache keys on the input data, not the permutation code — if you change
# how the test itself works, force a recompute with --rerun-perm.
PERM_CACHE <- file.path(OUTDIR, "perm_cache.rds")
RERUN_PERM <- ("--rerun-perm" %in% commandArgs(TRUE)) ||
              tolower(Sys.getenv("RERUN_PERM")) %in% c("1", "true", "yes") ||
              isTRUE(getOption("rerun_perm"))

# ---- observed statistics + permutation machinery (fast; always computed) -----
pairs <- read.csv(PAIRS_PD, stringsAsFactors = FALSE)
# index-case spatial analysis = PD48838 only. Require the tumour column and a non-empty
# subset so this can never silently fall through to the full all-tumour set.
if (!("tumour" %in% names(pairs))) stop("PAIRS_PD lacks a 'tumour' column; cannot subset PD48838: ", PAIRS_PD)
pairs <- subset(pairs, tumour == "PD48838")
if (nrow(pairs) == 0) stop("no PD48838 rows found in ", PAIRS_PD)
pairs$section <- factor(pairs$section)

regression_stats_of <- function(y, sp, hi) {
  dat <- data.frame(y = y, spatial_z = as.numeric(scale(sp)), histo_diff = hi)
  R2_full <- summary(lm(y ~ spatial_z + histo_diff, data = dat))$r.squared
  R2_sp   <- summary(lm(y ~ spatial_z,              data = dat))$r.squared
  R2_hi   <- summary(lm(y ~ histo_diff,             data = dat))$r.squared
  list(R2_full = R2_full,
       uniqueR2_spatial   = R2_full - R2_hi,
       uniqueR2_histology = R2_full - R2_sp,
       sharedR2 = R2_sp + R2_hi - R2_full)
}
# Phylogenetic distance is the patristic (branch-length, SNV) distance, which is
# branch-length scaled to remove sampling/survivor bias. SNV distance is used throughout.
obs <- regression_stats_of(pairs$phylo_patristic, pairs$spatial_um, pairs$histo_diff)
obs_delta_unique <- obs$uniqueR2_spatial - obs$uniqueR2_histology

blocks <- lapply(levels(pairs$section), function(s) {
  idx  <- which(pairs$section == s)
  cuts <- unique(c(pairs$cutA[idx], pairs$cutB[idx]))
  pos  <- setNames(seq_along(cuts), cuts); k <- length(cuts)
  M <- matrix(0, k, k)                                        # patristic (SNV) distances
  ii <- pos[pairs$cutA[idx]]; jj <- pos[pairs$cutB[idx]]
  # guard: section must be a COMPLETE, duplicate-free pairwise grid, else M keeps
  # artificial zeros at missing (i,j) cells that permutations could sample as real
  # distances of 0. (A permutation is a bijection, so it never hits the diagonal.)
  stopifnot(all(ii != jj),
            length(unique(apply(cbind(pmin(ii, jj), pmax(ii, jj)), 1, paste, collapse = "-"))) == k * (k - 1) / 2)
  for (r in seq_along(idx)) M[ii[r], jj[r]] <- M[jj[r], ii[r]] <- pairs$phylo_patristic[idx[r]]
  list(rows = idx, ii = ii, jj = jj, M = M, k = k)
})
permute_spatial <- function() {       # one within-section relabelling of the SNV distance matrix
  y <- numeric(nrow(pairs))
  for (b in blocks) {
    p <- sample.int(b$k)
    y[b$rows] <- b$M[cbind(p[b$ii], p[b$jj])]
  }
  y
}

# ---- run the permutation test, or reuse the cache ---------------------------
perm_sig <- list(n_pairs = nrow(pairs), N_PERM = N_PERM,
                 patr = round(sum(pairs$phylo_patristic, na.rm = TRUE), 6))
.pc <- if (!RERUN_PERM && file.exists(PERM_CACHE)) tryCatch(readRDS(PERM_CACHE), error = function(e) NULL) else NULL
if (!is.null(.pc) && identical(.pc$sig, perm_sig)) {
  null_delta <- .pc$null_delta; null_us <- .pc$null_us; null_uh <- .pc$null_uh
  message("== using cached permutations: ", PERM_CACHE, "  (force recompute with --rerun-perm) ==")
} else {
  message("== running permutation test (SNV/patristic distance; a few minutes; caching to ", basename(PERM_CACHE), ") ==")
  set.seed(1)
  null_delta <- null_us <- null_uh <- numeric(N_PERM)
  for (t in seq_len(N_PERM)) {
    s <- regression_stats_of(permute_spatial(), pairs$spatial_um, pairs$histo_diff)
    null_delta[t] <- s$uniqueR2_spatial - s$uniqueR2_histology
    null_us[t]    <- s$uniqueR2_spatial; null_uh[t] <- s$uniqueR2_histology
  }
  saveRDS(list(sig = perm_sig, null_delta = null_delta, null_us = null_us, null_uh = null_uh), PERM_CACHE)
}
p_delta <- p_upper(obs_delta_unique,       null_delta)
p_sp_u  <- p_upper(obs$uniqueR2_spatial,   null_us)
p_hi_u  <- p_upper(obs$uniqueR2_histology, null_uh)
cat(sprintf("\n== spatial regression (SNV/patristic phylogenetic distance) ==\n   spatial unique R2 = %.3f (p = %.4f); histology unique R2 = %.3f (p = %.3f); delta p = %.4f\n",
            obs$uniqueR2_spatial, p_sp_u, obs$uniqueR2_histology, p_hi_u, p_delta))

# per-section STANDARDIZED regression coefficients (spatial vs histology, within section).
# The response and BOTH predictors are z-scored, so the two coefficients share a common,
# dimensionless, cross-section-comparable scale ("SD change in phylo distance per 1 SD of
# the predictor"). This puts the continuous spatial term and the binary same/different
# histology term on one scale, and makes them comparable across sections even though one
# spatial SD corresponds to a different physical distance in each section (0.8-3.1 mm,
# varying ~4x). Caveat: histo_diff is binary, so its standardized beta is a point-biserial
# whose scaling carries a sqrt(p(1-p)) class-balance weight (here p 0.30-0.80 -> SD
# 0.40-0.47, a ~18% spread; p=1 sections are dropped by the sd()==0 guard).
per_section <- do.call(rbind, lapply(levels(pairs$section), function(s) {
  d <- pairs[pairs$section == s, ]
  if (nrow(d) < 6 || sd(d$histo_diff) == 0 || sd(d$spatial_um) == 0) return(NULL)
  d$y_z       <- as.numeric(scale(d$phylo_patristic))
  d$spatial_z <- as.numeric(scale(d$spatial_um))
  d$histo_z   <- as.numeric(scale(d$histo_diff))
  f <- lm(y_z ~ spatial_z + histo_z, data = d)
  data.frame(section = s, n = nrow(d),
             spatial_beta = unname(coef(f)["spatial_z"]),
             histology_beta = unname(coef(f)["histo_z"]))
}))
per_section_long <- tidyr::pivot_longer(per_section, c(spatial_beta, histology_beta),
                                        names_to = "predictor", values_to = "beta")
per_section_long$section_label <- sub("_Slide1$", "", per_section_long$section, ignore.case = TRUE)

# =============================================================================
# PART 2  teratoma topology score  (mirrors topology_dev_gct_teratoma.Rmd)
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
teratoma <- load_cohort(Sys.glob(TERA_GLOB), "teratoma", \(p) sub("_snv_.*$", "", basename(p)))
coorens  <- load_cohort(list.files(COORENS_DIR, "\\.tree$", full.names = TRUE), "coorens", \(p) sub("\\.tree$", "", basename(p)))
oliver   <- load_cohort(list.files(OLIVER_DIR,  "\\.tree$", full.names = TRUE), "oliver",  \(p) sub("\\.tree$", "", basename(p)))
trees0 <- c(teratoma, coorens, oliver)
for (i in seq_along(trees0)) if (trees0[[i]]$cohort == "coorens") trees0[[i]]$cohort <- coorens_group(trees0[[i]]$label)

cent <- read.csv(CENTROIDS, stringsAsFactors = FALSE); cent <- cent[!duplicated(cent$sample), ]
rownames(cent) <- cent$sample
# Teratoma units are grouped by BIOPSY (the letter-suffixed PD id, e.g. PD48838a),
# pooling that biopsy's microbiopsies ACROSS sections; a biopsy is kept if it has
# >= MIN_TIPS microbiopsies in total. This excludes IT12/IT13, whose individual
# biopsies each have < 6 microbiopsies.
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

# ---- centroid coverage check (teratoma units) -------------------------------
# The declustering (fps/decl) and cross-section dispersion (disp) checks silently
# DROP teratoma tips that lack a centroid (`%in% rownames(cent)` / NA section), so a
# tree<->centroid-table drift would quietly shrink those subsamples with no error.
# Report coverage per biopsy and warn (non-fatal) on any shortfall.
local({
  cov <- do.call(rbind, lapply(Filter(function(e) e$cohort == "teratoma", trees), function(e) {
    real <- setdiff(e$tree$tip.label, OUTGROUP)
    miss <- real[!(real %in% rownames(cent))]
    data.frame(biopsy = e$label, n_tips = length(real), n_missing = length(miss),
               missing = paste(miss, collapse = ","), stringsAsFactors = FALSE)
  }))
  tot_m <- sum(cov$n_missing)
  cat(sprintf("\n== centroid coverage (teratoma): %d units, %d tips, %d missing ==\n",
              nrow(cov), sum(cov$n_tips), tot_m))
  if (tot_m > 0) {
    bad <- cov[cov$n_missing > 0, ]
    warning(sprintf("%d teratoma tip(s) across %d unit(s) lack a centroid and will be ",
                    tot_m, nrow(bad)),
            "dropped from the fps/decl/disp subsampling. Affected: ",
            paste(sprintf("%s (%d/%d: %s)", bad$biopsy, bad$n_missing, bad$n_tips, bad$missing),
                  collapse = "; "), call. = FALSE)
  } else cat("   all teratoma tips have centroids.\n")
})
cohort_levels <- c("coorens_organ", "coorens_panbody", "oliver", "teratoma")
cohort_labs   <- c("Coorens organ", "Coorens pan-body", "Oliver GCT", "Teratoma")

# ---- display cohorts: Coorens organ + pan-body -> "Developmental"; Oliver -> "Malignant GCT" ----
DISP_LEVELS <- c("Developmental", "Teratoma", "Malignant GCT")
.CMAP <- c(coorens_organ = "Developmental", coorens_panbody = "Developmental",
           oliver = "Malignant GCT", teratoma = "Teratoma")
disp_cohort <- function(c) factor(unname(.CMAP[as.character(c)]), levels = DISP_LEVELS)
# teratoma relapse units: paper biopsy name ends in _R (piece suffix _pN stripped first)
is_relapse  <- function(label) grepl("_R$", pn(sub("_p[0-9]+$", "", as.character(label))))

subsample_tree <- function(entry) {
  tr <- entry$tree; real <- setdiff(tr$tip.label, OUTGROUP); keep_anc <- OUTGROUP %in% tr$tip.label
  do.call(rbind, lapply(seq_len(N_REPS), function(r) {
    keep <- sample(real, TARGET_N); if (keep_anc) keep <- c(keep, OUTGROUP)
    data.frame(cohort = entry$cohort, label = entry$label, t(metrics_of(keep.tip(tr, keep))))
  }))
}
metrics <- do.call(rbind, lapply(trees, subsample_tree))

DEV <- c("coorens_organ", "coorens_panbody")
ref_rep <- metrics[metrics$cohort %in% c(DEV, "oliver"), ]
ref_mu  <- vapply(metric3, function(k) mean(ref_rep[[k]], na.rm = TRUE), numeric(1))
ref_sd  <- vapply(metric3, function(k) sd(ref_rep[[k]],   na.rm = TRUE), numeric(1))
cancerness_of <- function(m) mean((m[metric3] - ref_mu) / ref_sd, na.rm = TRUE)
comp <- metrics |>
  mutate(z_tf = (trunk_fraction - ref_mu["trunk_fraction"]) / ref_sd["trunk_fraction"],
         z_g  = (gamma          - ref_mu["gamma"])          / ref_sd["gamma"],
         z_i  = (itr            - ref_mu["itr"])            / ref_sd["itr"],
         cancerness = rowMeans(cbind(z_tf, z_g, z_i), na.rm = TRUE))
spec <- comp |>
  group_by(cohort, label) |>
  summarise(score = median(cancerness, na.rm = TRUE),
            lo = quantile(cancerness, .25, na.rm = TRUE),
            hi = quantile(cancerness, .75, na.rm = TRUE), .groups = "drop") |>
  mutate(Cohort = disp_cohort(cohort))
score_of <- setNames(spec$score, spec$label)
kw_spec  <- kruskal.test(score ~ Cohort,                         # omnibus; computed on the PLOTTED
             data = filter(spec, !(cohort == "teratoma" & is_relapse(label))))$p.value  # population (relapse teratomas excluded, as in all score panels)
tree_med <- metrics |>
  group_by(cohort, label) |>
  summarise(trunk_fraction = median(trunk_fraction, na.rm = TRUE),
            gamma = median(gamma, na.rm = TRUE), itr = median(itr, na.rm = TRUE), .groups = "drop") |>
  mutate(Cohort = disp_cohort(cohort))

# ---- germ-cell (testis-only) developmental comparator (sensitivity analysis) ----
# Derive the z-scoring reference from a germ-cell-lineage developmental baseline:
# the testis developmental trees only (PD28690, PD43851 - the gonadal references) plus
# Oliver GCT, rather than pooled whole-body somatic organs. This tests whether the cohort
# separation is an artefact of comparing germ-cell tumours to somatic development.
testis_lab <- grep("testis", unique(metrics$label), value = TRUE, ignore.case = TRUE)
# guard: the testis-only reference MUST contain developmental (Coorens gonadal) trees.
# If no label matches 'testis', ref_rep_t silently collapses to Oliver GCT only, which
# would make the "germ-cell developmental baseline" meaningless without any visible error.
.dev_testis <- intersect(testis_lab, unique(metrics$label[metrics$cohort %in% DEV]))
if (!length(.dev_testis))
  stop("testis comparator: no developmental 'testis' trees matched in metrics$label -- the ",
       "germ-cell reference would be GCT-only. Check Coorens filenames / labels / MIN_TIPS.")
message("== testis comparator developmental refs (", length(.dev_testis), "): ",
        paste(.dev_testis, collapse = ", "), " ==")
ref_rep_t  <- metrics[(metrics$label %in% testis_lab & metrics$cohort %in% DEV) |
                        metrics$cohort == "oliver", ]
ref_mu_t   <- vapply(metric3, function(k) mean(ref_rep_t[[k]], na.rm = TRUE), numeric(1))
ref_sd_t   <- vapply(metric3, function(k) sd(ref_rep_t[[k]],   na.rm = TRUE), numeric(1))
spec_t <- metrics |>
  mutate(cz = rowMeans(cbind(
    (trunk_fraction - ref_mu_t["trunk_fraction"]) / ref_sd_t["trunk_fraction"],
    (gamma          - ref_mu_t["gamma"])          / ref_sd_t["gamma"],
    (itr            - ref_mu_t["itr"])            / ref_sd_t["itr"]), na.rm = TRUE)) |>
  group_by(cohort, label) |>
  summarise(score_testis = median(cz, na.rm = TRUE), .groups = "drop") |>
  mutate(Cohort = disp_cohort(cohort))
kw_testis  <- kruskal.test(score_testis ~ Cohort, data = spec_t)$p.value
testis_cmp <- merge(spec[, c("label", "cohort", "score")],
                    spec_t[, c("label", "score_testis")], by = "label")
testis_cmp$Cohort <- disp_cohort(testis_cmp$cohort)
write.csv(testis_cmp[, c("label", "Cohort", "score", "score_testis")],
          file.path(OUTDIR, "testis_comparator_by_unit.csv"), row.names = FALSE)
testis_summary <- as.data.frame(rbind(
  pooled_ref = tapply(testis_cmp$score,        testis_cmp$Cohort, median),
  testis_ref = tapply(testis_cmp$score_testis, testis_cmp$Cohort, median)))
testis_summary$kruskal_p <- c(kruskal.test(score ~ Cohort, testis_cmp)$p.value, kw_testis)
write.csv(testis_summary, file.path(OUTDIR, "testis_comparator_summary.csv"))
cat("\n== germ-cell (testis-only) developmental comparator ==\n")
cat("reference =", paste(testis_lab, collapse = ", "), "+ Oliver GCT\n")
cat("cohort median cancer-likeness (pooled somatic ref vs testis-only ref):\n")
print(round(testis_summary, 3))
.subt <- droplevels(spec_t[spec_t$Cohort %in% c("Developmental", "Teratoma"), ])
cat("Developmental vs Teratoma under testis reference: Wilcoxon p =",
    signif(wilcox.test(score_testis ~ Cohort, data = .subt)$p.value, 3), "\n")

# absolute trunk length per unit + cross-cohort test
trunk_abs <- do.call(rbind, lapply(trees, function(e)
  data.frame(cohort = e$cohort, label = e$label, trunk = trunk_len_abs(e$tree)))) |>
  mutate(Cohort = disp_cohort(cohort))
kw_trunk <- kruskal.test(trunk ~ Cohort,                         # matches the plotted trunk panel
             data = filter(trunk_abs, !(cohort == "teratoma" & is_relapse(label))))$p.value  # (relapse teratomas excluded)

# per-piece stage / burden / score (confounder panels)
relapse_pieces  <- c("PD48838g", "PD48838h", "PD48838i", "PD57058a", "PD55239c")
primary_pieces  <- c("PD48838a", "PD48838b", "PD48838c", "PD48838d", "PD48838e", "PD48838f", "PD57058c", "PD55239a")
relapse_tumours <- c("PD55136", "PD52561")
piece_stage <- function(l) {
  b <- sub("_p[0-9]+$", "", l)
  if (b %in% relapse_pieces) return("Relapse"); if (b %in% primary_pieces) return("Primary")
  if (sub("[a-z].*$", "", b) %in% relapse_tumours) "Relapse" else "Primary"
}
unit_burden <- function(e) { tips <- setdiff(e$tree$tip.label, OUTGROUP); d <- node.depth.edgelength(e$tree); mean(d[match(tips, e$tree$tip.label)]) }
tera_units <- do.call(rbind, lapply(Filter(function(e) e$cohort == "teratoma", trees), function(e)
  data.frame(label = e$label, tumour = sub("[a-z].*$", "", sub("_p[0-9]+$", "", e$label)),
             burden = unit_burden(e), stage = piece_stage(e$label), score = score_of[[e$label]])))
rho_b <- suppressWarnings(cor(tera_units$burden, tera_units$score, method = "spearman"))

# per-unit score + mutation burden + cohort for ALL cohorts (feeds burden_age_confounding.R)
allunit_scores <- do.call(rbind, lapply(trees, function(e) data.frame(
  unit    = e$label,
  patient = regmatches(e$label, regexpr("PD[0-9]+", e$label)),
  cohort  = as.character(disp_cohort(e$cohort)),
  score   = score_of[[e$label]],
  burden  = unit_burden(e))))
write.csv(allunit_scores, file.path(OUTDIR, "scores_by_unit_allcohorts.csv"), row.names = FALSE)

# declustering robustness: score under random vs farthest-point dispersion subsampling
fps <- function(tips, target) {
  tips <- tips[tips %in% rownames(cent)]; if (length(tips) <= target) return(tips)
  D <- as.matrix(dist(cent[tips, c("x_um", "y_um")])); dimnames(D) <- list(tips, tips)
  sel <- sample(tips, 1)
  while (length(sel) < target) { rem <- setdiff(tips, sel); mind <- apply(D[rem, sel, drop = FALSE], 1, min); sel <- c(sel, rem[which.max(mind)]) }
  sel
}
subsample_metrics <- function(tr, target, mode = "random") {
  real <- setdiff(tr$tip.label, OUTGROUP); if (mode == "fps") real <- real[real %in% rownames(cent)]
  if (length(real) < target) return(NULL)
  keep <- if (mode == "fps") fps(real, target) else sample(real, target)
  if (OUTGROUP %in% tr$tip.label) keep <- c(keep, OUTGROUP)
  metrics_of(keep.tip(tr, keep))
}
set.seed(11)
decl <- do.call(rbind, lapply(Filter(function(e) e$cohort == "teratoma", trees), function(e) {
  real <- intersect(setdiff(e$tree$tip.label, OUTGROUP), rownames(cent)); if (length(real) < TARGET_N) return(NULL)
  aR <- aF <- numeric(0)
  for (r in seq_len(80)) {
    mR <- subsample_metrics(e$tree, TARGET_N, "random"); if (!is.null(mR)) aR <- c(aR, cancerness_of(mR))
    mF <- subsample_metrics(e$tree, TARGET_N, "fps");    if (!is.null(mF)) aF <- c(aF, cancerness_of(mF))
  }
  data.frame(biopsy = e$label, donor = sub("[a-z].*$", "", e$label),
             score_random = median(aR, na.rm = TRUE), score_disp = median(aF, na.rm = TRUE))
}))

# cross-section dispersion robustness: within each biopsy whose microbiopsies span
# >= 2 sections (a large physical separation - different slides, non-comparable
# coordinate frames), recompute the cancer-likeness score from spatially CLUSTERED
# subsamples (all 5 tips from the single largest section) vs DISPERSED subsamples
# (spread across sections), to confirm the score is not an artefact of clustering.
sec_of <- setNames(cent$section, rownames(cent))
alloc_dispersed <- function(sizes, k) {
  a <- setNames(integer(length(sizes)), names(sizes)); ord <- names(sort(sizes, decreasing = TRUE)); i <- 0
  while (sum(a) < k && i < 10000) { s <- ord[(i %% length(ord)) + 1]; if (a[s] < sizes[s]) a[s] <- a[s] + 1L; i <- i + 1 }
  a[a > 0]
}
score_mode <- function(tr, secmap, mode, reps = N_REPS) {
  sizes <- vapply(secmap, length, integer(1)); vals <- numeric(reps)
  for (r in seq_len(reps)) {
    keep <- if (mode == "clustered") sample(secmap[[names(which.max(sizes))]], TARGET_N)
            else { al <- alloc_dispersed(sizes, TARGET_N)
                   unlist(lapply(names(al), function(s) sample(secmap[[s]], al[s])), use.names = FALSE) }
    if (OUTGROUP %in% tr$tip.label) keep <- c(keep, OUTGROUP)
    vals[r] <- cancerness_of(metrics_of(keep.tip(tr, keep)))
  }
  median(vals, na.rm = TRUE)
}
set.seed(12)
disp <- do.call(rbind, lapply(Filter(function(e) e$cohort == "teratoma", trees), function(e) {
  real <- setdiff(e$tree$tip.label, OUTGROUP)
  secmap <- split(real, sec_of[real]); secmap <- secmap[!is.na(names(secmap)) & names(secmap) != ""]
  sizes <- sort(vapply(secmap, length, integer(1)), decreasing = TRUE)
  if (length(sizes) < 2 || max(sizes) < TARGET_N) return(NULL)   # need a 5-tip single-section draw + a 2nd section
  data.frame(biopsy = e$label, paper = pn(e$label), n_sections = length(sizes),
             section_sizes = paste(sizes, collapse = "+"), score_whole = score_of[[e$label]],
             score_clustered = score_mode(e$tree, secmap, "clustered"),
             score_dispersed = score_mode(e$tree, secmap, "dispersed"))
}))
if (!is.null(disp)) {
  disp$delta <- disp$score_dispersed - disp$score_clustered
  write.csv(disp, file.path(OUTDIR, "cross_section_dispersion.csv"), row.names = FALSE)
}

# =============================================================================
# PART 3  phylogram-to-ggplot helper + example-tree picks
# =============================================================================
tdepth <- function(tr) { x <- node.depth.edgelength(tr); if (length(x)) max(x) else 0 }
# xmax: draw this tree on a COMMON absolute SNV scale (branch lengths / xmax) so
# several trees are directly comparable in width; sb: fixed scale-bar length in
# SNVs. Both NULL -> per-tree normalisation with an automatic (mx0/4) scale bar.
gg_phylo <- function(tr, edge_col = "grey30", lwd = 0.8, top_pad = 0.34, scalebar = FALSE,
                     xmax = NULL, sb = NULL) {
  tr <- ladderize(tr); root <- Ntip(tr) + 1L
  xx <- node.depth.edgelength(tr); mx0 <- max(xx)
  fixed <- !is.null(xmax) && is.finite(xmax) && xmax > 0
  denom <- if (fixed) xmax else if (mx0 > 0) mx0 else 1
  xx <- xx / denom
  yy <- numeric(Ntip(tr) + tr$Nnode); counter <- 0L
  assign_y <- function(node) {
    kids <- tr$edge[tr$edge[, 1] == node, 2]
    if (length(kids) == 0L) { counter <<- counter + 1L; yy[node] <<- counter; return(counter) }
    ys <- vapply(kids, assign_y, numeric(1)); yy[node] <<- mean(range(ys)); yy[node]
  }
  invisible(assign_y(root)); ed <- tr$edge
  horiz <- data.frame(x = xx[ed[, 1]], xend = xx[ed[, 2]], y = yy[ed[, 2]], yend = yy[ed[, 2]])
  vert  <- do.call(rbind, lapply(unique(ed[, 1]), function(p) {
    k <- ed[ed[, 1] == p, 2]; data.frame(x = xx[p], xend = xx[p], y = min(yy[k]), yend = max(yy[k])) }))
  g <- ggplot() +
    geom_segment(data = horiz, aes(x, y, xend = xend, yend = yend), colour = edge_col, linewidth = lwd) +
    geom_segment(data = vert,  aes(x, y, xend = xend, yend = yend), colour = edge_col, linewidth = lwd) +
    scale_x_continuous(limits = if (fixed) c(0, 1) else c(NA, NA),
                       expand = expansion(mult = c(0.03, 0.06))) +
    scale_y_continuous(expand = expansion(mult = c(if (scalebar) 0.12 else 0.03, top_pad))) +
    theme_void(base_size = 11) + theme(plot.margin = margin(3, 6, 3, 6))
  if (scalebar && is.finite(mx0) && mx0 > 0) {          # branch-length scale bar (SNVs)
    sbv <- if (!is.null(sb)) sb else signif(mx0 / 4, 1)
    if (sbv > mx0) sbv <- signif(mx0 / 2, 1)            # never draw a bar wider than the tree
    yb <- 1 - 0.10 * max(1, Ntip(tr))
    g <- g + coord_cartesian(clip = "off") +
      annotate("segment", x = 0, xend = sbv / denom, y = yb, yend = yb, linewidth = 0.8, colour = "grey25") +
      annotate("text", x = sbv / denom / 2, y = yb, label = paste0(sbv, " SNVs"),
               vjust = 1.5, size = 3.0, colour = "grey25")
  }
  g
}
gg_lab <- function(entry, col, lab, tag = NULL, xmax = NULL, sb = NULL) {
  g <- gg_phylo(entry$tree, col, scalebar = TRUE, xmax = xmax, sb = sb) +
    annotate("text", x = 0, y = Inf, hjust = 0, vjust = 1.05, size = 3.0, fontface = "bold",
             colour = col, label = lab)
  if (!is.null(tag)) g <- g + labs(tag = tag) + theme(plot.tag = element_text(face = "bold", size = 16))
  g
}
tera_e  <- Filter(function(e) e$cohort == "teratoma" && !is_relapse(e$label), trees)
sc_te   <- score_of[vapply(tera_e, function(e) e$label, "")]
tera_ex <- tera_e[[which.min(abs(sc_te - median(sc_te, na.rm = TRUE)))]]
ntx     <- sum(tera_ex$tree$tip.label != OUTGROUP)
pick_n  <- function(coh) {
  cand <- Filter(function(e) e$cohort %in% coh, trees)
  ns <- vapply(cand, function(e) sum(e$tree$tip.label != OUTGROUP), numeric(1))
  cand[[which.min(abs(ns - ntx))]]
}
coorens_ex <- pick_n(DEV); oliver_ex <- pick_n("oliver")
# developmental anchor = a LOW-BURDEN germ-cell (testis) tree, size-matched to the
# teratoma example, so the dev anchor sits naturally on the shared teratoma SNV scale.
.testis <- Filter(function(e) e$cohort %in% DEV && grepl("testis", e$label, ignore.case = TRUE), trees)
if (length(.testis)) {
  .tn <- vapply(.testis, function(e) sum(e$tree$tip.label != OUTGROUP), numeric(1))
  coorens_ex <- .testis[[which.min(abs(.tn - ntx))]]
}

# =============================================================================
# PART 4  panels  (no titles/subtitles; tags + axis labels; stats annotated)
# =============================================================================
COH_ORDER <- c("Developmental", "Teratoma", "Malignant GCT")

# BH-adjusted pairwise Wilcoxon between all cohorts -> significant-bracket coords
# (linear y-scale); returns a fixed set of columns so it composes across facets.
bracket_df <- function(value, grp, gap = 0.09) {
  grp  <- factor(as.character(grp), levels = COH_ORDER)
  xpos <- setNames(seq_along(levels(grp)), levels(grp))
  pw   <- suppressWarnings(pairwise.wilcox.test(value, grp, p.adjust.method = "BH"))
  d <- as.data.frame(as.table(pw$p.value)); names(d) <- c("g1", "g2", "p")
  d <- d[!is.na(d$p) & d$p < 0.05, , drop = FALSE]
  rng <- range(value, na.rm = TRUE); span <- diff(rng); if (!is.finite(span) || span == 0) span <- 1
  if (nrow(d)) {
    d$x <- xpos[as.character(d$g1)]; d$xend <- xpos[as.character(d$g2)]
    d <- d[order(abs(d$xend - d$x), pmin(d$x, d$xend)), ]
    d$step <- seq_len(nrow(d)); d$y <- rng[2] + gap * span * d$step
    d$xmid <- (d$x + d$xend) / 2; d$lab <- star(d$p)
  } else {
    d$x <- numeric(0); d$xend <- numeric(0); d$step <- integer(0)
    d$y <- numeric(0); d$xmid <- numeric(0); d$lab <- character(0)
  }
  d
}

## ---- MAIN A : cancer-likeness spectrum (pairwise cohort tests) -------------
spec_o   <- spec |> filter(!(cohort == "teratoma" & is_relapse(label))) |>
  mutate(Cohort = factor(as.character(Cohort), levels = COH_ORDER))
brk_spec <- bracket_df(spec_o$score, spec_o$Cohort)
pSpec <- ggplot(spec_o, aes(Cohort, score, fill = Cohort)) +
  geom_boxplot(outlier.shape = NA, alpha = .40, width = .62) +
  geom_jitter(shape = 21, colour = "grey25", width = .12, size = 1.2, alpha = .85) +
  geom_segment(data = brk_spec, aes(x = x, xend = xend, y = y, yend = y), inherit.aes = FALSE,
               linewidth = 0.4, colour = "grey20") +
  geom_text(data = brk_spec, aes(x = xmid, y = y, label = lab), inherit.aes = FALSE,
            vjust = -0.1, size = 4.6, fontface = "bold") +
  scale_fill_manual(values = PAL_COHORT, guide = "none") +
  scale_x_discrete(labels = function(x) sub("^Malignant GCT$", "Malignant\nGCT", sub("^Developmental$", "Dev", x))) +
  scale_y_continuous(expand = expansion(mult = c(0.03, 0.16))) +
  labs(x = NULL, y = "Cancer-likeness score\n(developmental to cancer)", tag = "A") +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5),
        axis.title  = element_text(size = 16, face = "bold"),
        axis.text   = element_text(size = 13))

## ---- MAIN B : three shape metrics (pairwise cohort tests per metric) -------
metric_long <- tree_med |>
  filter(!(cohort == "teratoma" & is_relapse(label))) |>
  mutate(Cohort = factor(as.character(Cohort), levels = COH_ORDER)) |>
  pivot_longer(c(trunk_fraction, gamma, itr), names_to = "metric", values_to = "value") |>
  mutate(Metric = factor(c(trunk_fraction = "Trunk fraction", gamma = "Gamma (Pybus-Harvey)",
                           itr = "Internal / terminal")[metric],
                         levels = c("Trunk fraction", "Gamma (Pybus-Harvey)", "Internal / terminal")))
brk_metric <- metric_long |> group_by(Metric) |>
  group_modify(~ bracket_df(.x$value, .x$Cohort)) |> ungroup()
pMetric <- ggplot(metric_long, aes(Cohort, value, fill = Cohort)) +
  geom_boxplot(outlier.shape = NA, alpha = .45, width = .62) +
  geom_jitter(shape = 21, colour = "grey25", width = .12, size = 0.9, alpha = .8) +
  facet_wrap(~Metric, scales = "free_y", nrow = 1) +
  geom_segment(data = brk_metric, aes(x = x, xend = xend, y = y, yend = y), inherit.aes = FALSE,
               linewidth = 0.4, colour = "grey20") +
  geom_text(data = brk_metric, aes(x = xmid, y = y, label = lab), inherit.aes = FALSE,
            vjust = -0.1, size = 4.1, fontface = "bold") +
  scale_fill_manual(values = PAL_COHORT, guide = "none") +
  scale_x_discrete(labels = function(x) sub("^Malignant GCT$", "Malignant\nGCT", sub("^Developmental$", "Dev", x))) +   # shorten to avoid overlap
  scale_y_continuous(expand = expansion(mult = c(0.03, 0.16))) +
  labs(x = NULL, y = "Size-matched value (5 tips)", tag = "B") +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5),
        axis.title  = element_text(size = 16, face = "bold"),
        axis.text   = element_text(size = 13),
        strip.text  = element_text(size = 15, face = "bold"))

## ---- MAIN C : truncal length (molecular clock; pairwise cohort tests) ------
trunk_abs <- trunk_abs |> filter(!(cohort == "teratoma" & is_relapse(label))) |>
  mutate(Cohort = factor(as.character(Cohort), levels = COH_ORDER))
lev_t  <- levels(trunk_abs$Cohort); xpos_t <- setNames(seq_along(lev_t), lev_t)
pw_t   <- suppressWarnings(pairwise.wilcox.test(trunk_abs$trunk, trunk_abs$Cohort, p.adjust.method = "BH"))
sig_t  <- as.data.frame(as.table(pw_t$p.value)) |> setNames(c("g1", "g2", "p")) |>
  filter(!is.na(p), p < 0.05) |>
  mutate(x = xpos_t[as.character(g1)], xend = xpos_t[as.character(g2)]) |>
  arrange(abs(xend - x)) |>
  mutate(step = row_number(), y = expm1(log1p(max(trunk_abs$trunk)) + 0.35 + 0.80 * (step - 1)),
         xmid = (x + xend) / 2, lab = star(p))
pTrunk <- ggplot(trunk_abs, aes(Cohort, trunk)) +
  geom_boxplot(aes(fill = Cohort), outlier.shape = NA, alpha = .45, width = .6) +
  geom_jitter(aes(fill = Cohort), width = .12, size = 1.2, alpha = .8, shape = 21, colour = "grey25") +
  scale_fill_manual(values = PAL_COHORT, guide = "none") +
  scale_x_discrete(labels = function(x) sub("^Malignant GCT$", "Malignant\nGCT", sub("^Developmental$", "Dev", x))) +
  scale_y_continuous(trans = "log1p", breaks = c(0, 10, 30, 100, 300, 1000, 3000),
                     expand = expansion(mult = c(0.02, 0.10))) +
  labs(x = NULL, y = "Truncal length (SNVs, log1p)", tag = "C") +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5),
        axis.title  = element_text(size = 16, face = "bold"),
        axis.text   = element_text(size = 13))
if (nrow(sig_t) > 0)
  pTrunk <- pTrunk +
    geom_segment(data = sig_t, aes(x = x, xend = xend, y = y, yend = y), inherit.aes = FALSE,
                 linewidth = 0.4, colour = "grey20") +
    geom_text(data = sig_t, aes(x = xmid, y = y, label = lab), inherit.aes = FALSE,
              vjust = -0.45, size = 4.6, fontface = "bold")

## ---- SUPP 1 : spatial panels -----------------------------------------------
pScatter <- ggplot(pairs, aes(spatial_um / 1000, phylo_patristic, colour = factor(histo_diff))) +
  geom_jitter(height = .25, alpha = .55, size = 1.4) +
  geom_smooth(method = "lm", se = FALSE, colour = "black", linewidth = 1) +
  scale_colour_manual(values = c("0" = PAL_HISTO[["Same histology"]], "1" = PAL_HISTO[["Different histology"]]),
                      labels = c("Same histology", "Different histology"), name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  labs(x = "Spatial distance (mm)", y = "Phylogenetic distance (SNVs)", tag = "A")

partition <- data.frame(
  component = factor(c("Spatial\n(unique)", "Shared", "Histology\n(unique)"),
                     levels = c("Spatial\n(unique)", "Shared", "Histology\n(unique)")),
  pct = 100 * c(obs$uniqueR2_spatial, obs$sharedR2, obs$uniqueR2_histology))
pPartition <- ggplot(partition, aes(pct, component, fill = component)) +
  geom_col(width = .62) +
  geom_text(aes(label = sprintf("%.1f", pct)), hjust = -0.15, size = 5, fontface = "bold") +
  scale_fill_manual(values = c("Spatial\n(unique)" = PAL_ROLE[["Spatial"]], "Shared" = PAL_ROLE[["Shared"]],
                               "Histology\n(unique)" = PAL_ROLE[["Histology"]]), guide = "none") +
  scale_y_discrete(limits = rev(levels(partition$component))) +          # Spatial at top
  scale_x_continuous(expand = expansion(mult = c(0, 0.18))) +
  labs(x = "Variance in phylo. distance (%)", y = NULL, tag = "B")

pPerSection <- ggplot(per_section_long, aes(beta, reorder(pn(section_label), n))) +
  geom_vline(xintercept = 0, colour = "grey50") +
  geom_line(aes(group = section), colour = "grey80", linewidth = 1) +
  geom_point(aes(colour = predictor, size = n)) +
  scale_colour_manual(values = c(spatial_beta = PAL_ROLE[["Spatial"]], histology_beta = PAL_ROLE[["Histology"]]),
                      labels = c(spatial_beta = "Spatial", histology_beta = "Histology"), name = NULL) +
  scale_size_continuous(name = "Pairs (n)") +
  labs(x = "Standardized coefficient (per 1 SD)", y = "Section", tag = "C") +
  scale_x_continuous(expand = expansion(mult = c(0.08, 0.14))) +
  theme(legend.box = "vertical", legend.spacing.y = unit(1, "pt"),
        plot.margin = margin(t = 6, r = 18, b = 6, l = 6))

pPerm <- ggplot(data.frame(delta = null_delta), aes(delta)) +
  geom_histogram(bins = 40, fill = "grey80", colour = "white", linewidth = 0.2) +
  geom_vline(xintercept = obs_delta_unique, colour = PAL_ROLE[["Spatial"]], linewidth = 1.2) +
  annotate("label", x = obs_delta_unique, y = Inf, vjust = 1.3, hjust = 1.05, size = 3.2, label.size = 0,
           fill = "white", fontface = "bold", colour = PAL_ROLE[["Spatial"]],
           label = sprintf("observed = %+.3f\nperm p = %.4f", obs_delta_unique, p_delta)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = "Δ unique R²  (Spatial − Histology)", y = "Permutations", tag = "D")

## ---- SUPP 2 : teratoma-topology support + confounders ----------------------
spec_full <- spec |> filter(!(cohort == "teratoma" & is_relapse(label))) |>
  mutate(disp = pn(label), label_f = factor(disp, disp[order(score)]))
pSpecFull <- ggplot(spec_full, aes(score, label_f, colour = Cohort)) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = .5, alpha = .5) +
  geom_point(size = 1.8) +
  scale_colour_manual(values = PAL_COHORT, name = NULL) +
  labs(x = "Cancer-likeness score (developmental to cancer)", y = NULL, tag = "A") +
  theme(axis.text.y = element_text(size = 7), legend.position = "right")

trunk_unit <- do.call(rbind, lapply(trees, function(e) data.frame(cohort = e$cohort, label = e$label, k = trunk_len_abs(e$tree))))
pois_lo <- function(k) ifelse(k <= 0, 0, qchisq(0.025, 2 * k) / 2)
pois_hi <- function(k) qchisq(0.975, 2 * (k + 1)) / 2
trunk_unit <- trunk_unit |>
  filter(!(cohort == "teratoma" & is_relapse(label))) |>
  mutate(Cohort = disp_cohort(cohort), lo = pois_lo(k), hi = pois_hi(k),
         disp = pn(label), label_f = factor(disp, disp[order(k)]))
pTrunkCI <- ggplot(trunk_unit, aes(k, label_f, colour = Cohort)) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = .5, alpha = .7) +
  geom_point(size = 1.5) +
  scale_colour_manual(values = PAL_COHORT, name = NULL) +
  scale_x_continuous(trans = "log1p", breaks = c(0, 10, 30, 100, 300, 1000, 3000)) +
  labs(x = "Truncal length (SNVs, Poisson 95% CI)", y = NULL, tag = "B") +
  theme(axis.text.y = element_text(size = 6.5), legend.position = "right")

# example trees spanning the developmental -> cancer gradient (MAIN figure panel D)
# each tree fills its own panel width (per-tree scaling); a fixed-VALUE SNV scale
# bar gives the reference - 50 SNVs for dev + teratoma, 300 SNVs for the deeper GCT.
TERA_SB <- 50; GCT_SB <- 300
tE1 <- gg_lab(coorens_ex, PAL_COHORT[["Developmental"]], sprintf("Developmental\n%s", pn(coorens_ex$label)), tag = "D", sb = TERA_SB)
tE2 <- gg_lab(tera_ex,    PAL_COHORT[["Teratoma"]],       sprintf("Teratoma\n%s", pn(tera_ex$label)),          sb = TERA_SB)
tE3 <- gg_lab(oliver_ex,  PAL_COHORT[["Malignant GCT"]],            sprintf("Malignant GCT\n%s", pn(oliver_ex$label)),              sb = GCT_SB)
treeRow <- tE1 | tE2 | tE3

# within-tumour primary vs relapse (relapse tends to be more cancer-like)
both_stage <- tera_units |> group_by(tumour) |> filter(dplyr::n_distinct(stage) == 2) |> ungroup() |>
  mutate(tumour = ppat(tumour), plabel = pn(label))
pRelapse <- ggplot(both_stage, aes(stage, score, colour = stage)) +
  geom_point(size = 3) +
  facet_wrap(~tumour, scales = "free_x") +
  scale_colour_manual(values = PAL_STAGE, guide = "none") +
  expand_limits(y = 0) +                       # anchor the y-axis at 0 (score baseline visible)
  labs(x = NULL, y = "Cancer-likeness score", tag = "C")

pBurden <- ggplot(tera_units, aes(burden, score, colour = stage)) +
  geom_point(size = 2.6) +
  annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.4, size = 3, colour = "grey30",
           label = sprintf("Spearman = %.2f", rho_b)) +
  scale_x_continuous(trans = "log10") +
  scale_colour_manual(values = PAL_STAGE, name = NULL) +
  labs(x = "Mean per-cut mutation burden\n(SNVs, log10)", y = "Cancer-likeness score", tag = "D")

lim_d <- range(c(decl$score_random, decl$score_disp), na.rm = TRUE)
# order the legend (and colour assignment) by paper id (IT01, IT02, ...)
.dord <- unique(decl$donor); .dord <- .dord[order(ppat(.dord))]
decl$donor <- factor(decl$donor, levels = .dord)
pDecluster <- ggplot(decl, aes(score_random, score_disp)) +
  geom_abline(slope = 1, intercept = 0, linetype = 3, colour = "grey60") +
  geom_point(aes(colour = donor), size = 2.2) +
  scale_colour_discrete(labels = ppat, name = "Tumour") +   # legend explains the point colours
  coord_equal(xlim = lim_d, ylim = lim_d) +
  labs(x = "Score (random)", y = "Score (dispersion)", tag = "E") +
  theme(axis.title = element_text(size = 15, face = "bold"), axis.text = element_text(size = 13),
        plot.margin = margin(6, 10, 6, 6),
        legend.position = "right", legend.key.size = unit(1.0, "lines"),
        legend.text = element_text(size = 11), legend.title = element_text(size = 12, face = "bold"))

# =============================================================================
# PART 5  assemble & save
# =============================================================================
save_fig <- function(plot, name, w, h) {
  dev_pdf <- if (isTRUE(capabilities("cairo"))) cairo_pdf else grDevices::pdf
  ggsave(file.path(OUTDIR, paste0(name, ".pdf")), plot, width = w, height = h, device = dev_pdf, bg = "white")
  ggsave(file.path(OUTDIR, paste0(name, ".png")), plot, width = w, height = h, dpi = 300, bg = "white")
}

# gradient-trees supplementary: every eligible PRIMARY teratoma unit (relapses excluded via
# tera_e) + reference anchors, shaded by score
rng_s   <- range(spec$score, na.rm = TRUE)
ramp    <- colorRampPalette(c(GRAD_LO, "grey80", GRAD_HI))(101)   # blue -> vermillion (red-green CB-safe)
col_for <- function(s) ramp[pmax(1, pmin(101, round(1 + 100 * (s - rng_s[1]) / diff(rng_s))))]
grad_list <- c(list(coorens_ex), tera_e[order(sc_te)], list(oliver_ex))
# each tree fills its own panel width (per-tree scaling); a fixed-VALUE SNV scale
# bar gives the reference (50 SNVs for dev + teratoma, 300 SNVs for the GCT anchor).
grad_plots <- lapply(seq_along(grad_list), function(i) {
  e <- grad_list[[i]]; s <- score_of[[e$label]]
  is_gct <- i == length(grad_list)
  is_anchor <- i == 1 || is_gct
  anchor <- if (i == 1) "\n(Dev anchor)" else if (is_gct) "\n(Malignant GCT anchor)" else ""
  # anchor panels carry a 2nd label line, so give them a little more top headroom
  gg_phylo(e$tree, col_for(s), lwd = 1.6, top_pad = if (is_anchor) 0.36 else 0.22, scalebar = TRUE,
           sb = if (is_gct) GCT_SB else TERA_SB) +
    annotate("text", x = 0, y = Inf, hjust = 0, vjust = 1.1, size = 5.2, fontface = "bold",
             colour = "grey20", label = sprintf("%s  %+.2f%s", pn(e$label), s, anchor)) +
    theme(plot.margin = margin(2, 6, 14, 6))   # row spacing between trees
})
sc_bar <- data.frame(x = seq(rng_s[1], rng_s[2], length.out = 200))
# tall tile spanning the full x range fills the corner cell (both width and height)
pScale <- ggplot(sc_bar, aes(x = x, y = 0.5, fill = x)) +
  geom_tile(height = 1) +
  scale_fill_gradientn(colours = ramp, guide = "none") +
  annotate("text", x = rng_s[1], y = 1.18, label = "developmental", hjust = 0, vjust = 0,
           size = 7, fontface = "bold", colour = GRAD_LO) +
  annotate("text", x = rng_s[2], y = 1.18, label = "cancer-like", hjust = 1, vjust = 0,
           size = 7, fontface = "bold", colour = GRAD_HI) +
  scale_y_continuous(limits = c(0, 1.85), expand = c(0, 0)) +
  scale_x_continuous(expand = c(0, 0)) +                          # bar spans the full cell width
  labs(x = "cancer-likeness score", y = NULL) +
  theme_minimal(base_size = 11) +
  theme(axis.text.y = element_blank(), panel.grid = element_blank(),
        axis.text.x  = element_text(size = 18),
        axis.title.x = element_text(face = "bold", size = 22),
        plot.margin  = margin(6, 6, 8, 6))

# MAIN = topology: spectrum (A) / three metrics (B) / truncal clock (C) + example trees (D)
main <- pSpec / pMetric / (pTrunk | treeRow) + plot_layout(heights = c(0.9, 1.1, 1))
save_fig(main, "main_figure", w = 13, h = 12)

# SUPP 1 = spatial (PD48838): scatter, variance partition, per-section coefficients, permutation null
supp1 <- (pScatter | pPartition) / (pPerSection | pPerm)
save_fig(supp1, "supp_figure_1_spatial", w = 12, h = 10)

# SUPP 2 = teratoma confounders (A spectrum, B truncal CI, C relapse, D burden, E declustering)
supp2 <- (pSpecFull | pTrunkCI) / (pRelapse | pBurden | pDecluster) + plot_layout(heights = c(1.5, 1))
save_fig(supp2, "supp_figure_2_teratoma", w = 14, h = 11)

# SUPP 3 = every eligible PRIMARY teratoma unit shaded by its cancer-likeness score (+ colour scale)
# trees only: the bottom-right cell is left BLANK so the colour scale can be added
# in external software. The scale is also exported on its own (vector) to import/position.
# Reserve the trailing blank cell EXPLICITLY (don't rely on the unit count): pad the
# 4-column grid with spacers so there is always >= 1 empty bottom-right cell.
n_pad     <- 4 - (length(grad_plots) %% 4)          # 1..4 spacers; 4 when already a full row
grad_cells <- c(grad_plots, replicate(n_pad, patchwork::plot_spacer(), simplify = FALSE))
supp3 <- patchwork::wrap_plots(grad_cells, ncol = 4)
save_fig(supp3, "supp_figure_3_gradient_trees", w = 12, h = 13)
save_fig(pScale, "supp_figure_3_colour_scale", w = 4.5, h = 1.3)

## ---- SUPP 4 : cancer-likeness under two developmental references ------------
# Side-by-side boxplots: the pooled somatic developmental reference used in the
# main text vs a germ-cell (testis-only) developmental reference (a lineage-matched
# control). Same shared y-axis so the downward re-centring is visible while the
# cohort separation (identical Kruskal-Wallis) is preserved.
ref_src <- testis_cmp |>
  filter(!(cohort == "teratoma" & is_relapse(label))) |>
  mutate(Cohort = factor(as.character(Cohort), levels = COH_ORDER))
ref_long <- rbind(
  data.frame(Cohort = ref_src$Cohort, score = ref_src$score,        reference = "Pooled somatic reference"),
  data.frame(Cohort = ref_src$Cohort, score = ref_src$score_testis, reference = "Testis-only germ-cell reference"))
ref_long$reference <- factor(ref_long$reference,
  levels = c("Pooled somatic reference", "Testis-only germ-cell reference"))
brk_ref <- do.call(rbind, lapply(levels(ref_long$reference), function(rf) {
  d <- ref_long[ref_long$reference == rf, ]
  b <- bracket_df(d$score, d$Cohort)
  if (nrow(b)) b$reference <- factor(rf, levels = levels(ref_long$reference))
  b
}))
pRefCmp <- ggplot(ref_long, aes(Cohort, score, fill = Cohort)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey60") +
  geom_boxplot(outlier.shape = NA, alpha = .40, width = .62) +
  geom_jitter(shape = 21, colour = "grey25", width = .12, size = 1.2, alpha = .85) +
  facet_wrap(~ reference) +
  scale_fill_manual(values = PAL_COHORT, guide = "none") +
  scale_x_discrete(labels = function(x) sub("^Malignant GCT$", "Malignant\nGCT", sub("^Developmental$", "Dev", x))) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.16))) +
  labs(x = NULL, y = "Cancer-likeness score\n(developmental to cancer)") +
  theme(axis.title = element_text(size = 16, face = "bold"),
        axis.text  = element_text(size = 13),
        strip.text = element_text(size = 15, face = "bold"))
if (!is.null(brk_ref) && nrow(brk_ref)) pRefCmp <- pRefCmp +
  geom_segment(data = brk_ref, aes(x = x, xend = xend, y = y, yend = y), inherit.aes = FALSE,
               linewidth = 0.4, colour = "grey20") +
  geom_text(data = brk_ref, aes(x = xmid, y = y, label = lab), inherit.aes = FALSE,
            vjust = -0.1, size = 4.6, fontface = "bold")
save_fig(pRefCmp, "supp_figure_4_reference_comparison", w = 11, h = 5)

## ---- SUPP 5 : cross-section dispersion robustness --------------------------
# Within biopsies spanning >= 2 sections, cancer-likeness computed from spatially
# clustered (single-section) vs dispersed (across-section) subsamples; near-flat
# lines indicate the score is robust to spatial clustering of the microbiopsies.
if (!is.null(disp) && nrow(disp)) {
  disp_long <- tidyr::pivot_longer(disp, c(score_clustered, score_dispersed),
                                   names_to = "mode", values_to = "score")
  disp_long$mode <- factor(sub("score_", "", disp_long$mode),
                           levels = c("clustered", "dispersed"),
                           labels = c("Clustered\n(one section)", "Dispersed\n(across sections)"))
  pDisp <- ggplot(disp_long, aes(mode, score, group = biopsy)) +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey70") +
    geom_line(colour = "grey70", linewidth = 0.8) +
    geom_point(aes(colour = mode), size = 3.2) +
    geom_text(data = subset(disp_long, grepl("Dispersed", mode)), aes(label = paper),
              hjust = -0.12, size = 4, colour = "grey25") +
    scale_colour_manual(values = setNames(c(PAL_ROLE[["Histology"]], PAL_ROLE[["Spatial"]]),
                                          levels(disp_long$mode)), guide = "none") +
    scale_x_discrete(expand = expansion(mult = c(0.35, 0.7))) +
    scale_y_continuous(expand = expansion(mult = c(0.08, 0.12))) +
    labs(x = NULL, y = "Cancer-likeness score",
         subtitle = "Within-biopsy subsampling across a large between-section separation") +
    theme(axis.title = element_text(size = 16, face = "bold"), axis.text = element_text(size = 13),
          plot.subtitle = element_text(size = 13))
  save_fig(pDisp, "supp_figure_5_cross_section_dispersion", w = 6.5, h = 5)
}

cat("\nWrote to", OUTDIR, "\n")
cat(sprintf("PD48838 spatial unique R2=%.3f (p=%.4f), histology unique R2=%.3f (p=%.3f), delta p=%.4f\n",
            obs$uniqueR2_spatial, p_sp_u, obs$uniqueR2_histology, p_hi_u, p_delta))
# teratoma median is on PRIMARY units only, to match the plotted panels and kw_spec/kw_trunk
cat(sprintf("score medians: dev=%.2f, teratoma(primary)=%.2f, GCT=%.2f; KW p=%.1g; trunk KW p=%.1g; burden-score rho=%.2f\n",
            median(spec$score[spec$cohort %in% DEV]),
            median(spec$score[spec$cohort == "teratoma" & !is_relapse(spec$label)]),
            median(spec$score[spec$cohort == "oliver"]), kw_spec, kw_trunk, rho_b))

