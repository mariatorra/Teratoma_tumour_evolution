#!/usr/bin/env Rscript
# =============================================================================
# export_panels.R
# -----------------------------------------------------------------------------
# Exports every spatial-vs-histology and tree-topology plot as a SEPARATE
# high-resolution file, for assembly into figures in external software.
#
# Non-destructive: sources manuscript_figures.R unchanged, then re-exports the
# named panel objects it leaves in the global environment.
#
# For each panel it writes, into  manuscript_figures/panels/ :
#     <name>.pdf   vector, cairo_pdf  <- best for external vector-graphics software
#     <name>.svg   vector             <- also good for external vector-graphics software
#     <name>.png   raster, 600 dpi    <- for quick checks / slides
#
# Panel tags (A, B, C...) are STRIPPED so you can letter the figure yourself.
#
# Run:  Rscript export_panels.R
#       Rscript export_panels.R --no-svg          (skip SVG)
#       Rscript export_panels.R --dpi 300
#       Rscript export_panels.R --rerun-perm      (recompute the cached permutations)
#
# Permutations are cached by manuscript_figures.R, so repeat runs are fast; use
# --rerun-perm only after the underlying pair data changes.
# =============================================================================

args    <- commandArgs(trailingOnly = TRUE)
DPI     <- if (any(args == "--dpi")) as.numeric(args[which(args == "--dpi") + 1]) else 600
WANT_SVG<- !any(args == "--no-svg")
# by default the slow spatial permutations are reused from cache (see manuscript_figures.R);
# pass --rerun-perm to recompute them (e.g. after the pair data changes)
if (any(args == "--rerun-perm")) options(rerun_perm = TRUE)

# ---- locate this script's directory, then source the figure script ----------
this_file <- local({
  ca <- commandArgs(FALSE)
  m  <- grep("^--file=", ca, value = TRUE)
  if (length(m)) normalizePath(sub("^--file=", "", m[1])) else NA_character_
})
HERE <- if (!is.na(this_file)) dirname(this_file) else getwd()
SRC  <- file.path(HERE, "manuscript_figures.R")
# Fallbacks for interactive use (source()/paste), where commandArgs has no --file=
# and getwd() may not be the analysis folder:
if (!file.exists(SRC)) {
  cand <- c(file.path(getwd(), "manuscript_figures.R"),
            file.path(getwd(), "figures", "manuscript_figures.R"))
  hit  <- cand[file.exists(cand)]
  if (length(hit)) { SRC <- hit[1]; HERE <- dirname(SRC) }
}
if (!file.exists(SRC)) stop("Cannot find manuscript_figures.R. Set the working directory to the ",
                            "'analysis' folder (setwd) or run via Rscript. Looked in: ", SRC)

message("== sourcing manuscript_figures.R (this runs the permutations; takes a few minutes) ==")
source(SRC, local = FALSE, echo = FALSE)

suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(patchwork) })

# ---- shared figure palettes ----------------------------------------------
PALFILE  <- file.path(HERE, "palettes.R")
USE_PAL  <- file.exists(PALFILE)
if (USE_PAL) {
  source(PALFILE, local = FALSE)
  message("== applying shared palettes from palettes.R ==")
} else {
  message("note: palettes.R not found - keeping the script's own colours")
}

PANELDIR <- file.path(OUTDIR, "panels")
dir.create(PANELDIR, showWarnings = FALSE, recursive = TRUE)

# ---- re-skin panels where a genuine mapping to the shared palettes exists ----
# Only three panels map cleanly. The rest use categories with no counterpart in
# the shared palette scheme (reference cohorts; Spatial/Histology/Shared variance
# roles; same-vs-different histology) and are deliberately left alone - see
# the notes at the foot of this script.
if (USE_PAL) {

  # disease stage  ->  biopsy_group_colors
  st <- palette_covers(both_stage$stage, biopsy_group_colors)
  if (st$ok) {
    pRelapse <- suppressMessages(pRelapse +
      scale_colour_manual(values = biopsy_group_colors, guide = "none"))
    message("  [ok]   pRelapse    stage -> biopsy_group_colors")
  } else message("  [skip] pRelapse    stage values not in palette: ",
                 paste(st$missing, collapse = ", "))

  sb <- palette_covers(tera_units$stage, biopsy_group_colors)
  if (sb$ok) {
    pBurden <- suppressMessages(pBurden +
      scale_colour_manual(values = biopsy_group_colors, name = NULL))
    message("  [ok]   pBurden     stage -> biopsy_group_colors")
  } else message("  [skip] pBurden     stage values not in palette: ",
                 paste(sb$missing, collapse = ", "))

  # donor -> scale_fill_patient.  This panel had NO manual scale at all and was
  # using ggplot's default hue palette, so it was the furthest off-scheme.
  dn <- palette_covers(decl$donor, scale_fill_patient)
  if (dn$ok) {
    pDecluster <- suppressMessages(pDecluster +
      scale_colour_manual(values = scale_fill_patient, labels = ppat, name = "Tumour"))
    message("  [ok]   pDecluster  donor -> scale_fill_patient (legend kept)")
  } else message("  [skip] pDecluster  donors not in palette: ",
                 paste(dn$missing, collapse = ", "))

  # -- retire blue/red from the phylogenetics panels ---------------------------
  # Figure 1 uses blue/red for immature vs mature teratoma, so the same hues
  # here would read as a maturity contrast. Swap to the reserved palettes.
  message("  -- recolouring spatial and cohort contrasts (no blue/red) --")

  # Figure 3: cohort-coloured panels. Cohorts are now merged to three display
  # groups (Coorens organ+pan-body -> Developmental; Oliver -> GCT), so map the
  # shared Paul Tol colours onto those three keys (dev teal, teratoma
  # charcoal-neutral, GCT orange). palettes.R itself is left untouched.
  PAL_COHORT_ALT3 <- c(Developmental = unname(PAL_COHORT_ALT[["Coorens organ"]]),
                       Teratoma      = unname(PAL_COHORT_ALT[["Teratoma"]]),
                       "Malignant GCT" = unname(PAL_COHORT_ALT[["Oliver GCT"]]))
  pSpec     <- suppressMessages(pSpec     + scale_fill_manual(values = PAL_COHORT_ALT3, guide = "none"))
  pMetric   <- suppressMessages(pMetric   + scale_fill_manual(values = PAL_COHORT_ALT3, guide = "none"))
  pTrunk    <- suppressMessages(pTrunk    + scale_fill_manual(values = PAL_COHORT_ALT3, guide = "none"))
  pSpecFull <- suppressMessages(pSpecFull + scale_colour_manual(values = PAL_COHORT_ALT3, name = NULL))
  pTrunkCI  <- suppressMessages(pTrunkCI  + scale_colour_manual(values = PAL_COHORT_ALT3, name = NULL))
  message("  [ok]   pSpec/pMetric/pTrunk/pSpecFull/pTrunkCI  cohort -> PAL_COHORT_ALT (3 merged groups)")

  # Figure 2: spatial vs histology.  Labels re-declared because replacing a
  # scale also discards the labels attached to the original.
  pScatter <- suppressMessages(pScatter +
    scale_colour_manual(values = c("0" = PAL_HISTO_ALT[["Same histology"]],
                                   "1" = PAL_HISTO_ALT[["Different histology"]]),
                        labels = c("Same histology", "Different histology"), name = NULL))
  pPartition <- suppressMessages(pPartition +
    scale_fill_manual(values = c("Spatial\n(unique)"   = PAL_ROLE_ALT[["Spatial"]],
                                 "Shared"              = PAL_ROLE_ALT[["Shared"]],
                                 "Histology\n(unique)" = PAL_ROLE_ALT[["Histology"]]), guide = "none"))
  pPerSection <- suppressMessages(pPerSection +
    scale_colour_manual(values = c(spatial_beta = PAL_ROLE_ALT[["Spatial"]],
                                   histology_beta = PAL_ROLE_ALT[["Histology"]]),
                        labels = c(spatial_beta = "Spatial", histology_beta = "Histology"),
                        name = NULL))
  message("  [ok]   pScatter/pPartition/pPerSection  role -> PAL_ROLE_ALT")

  # Gradient trees: rebuild with the red-green colourblind-safe blue->vermillion
  # ramp (GRAD_LO/GRAD_HI from manuscript_figures.R), matching supp_figure_3.
  if (exists("grad_list") && exists("score_of") && exists("gg_phylo")) {
    ramp2    <- colorRampPalette(c(GRAD_LO, "grey80", GRAD_HI))(101)
    col_for2 <- function(s) ramp2[pmax(1, pmin(101, round(1 + 100 * (s - rng_s[1]) / diff(rng_s))))]
    grad_plots <- lapply(seq_along(grad_list), function(i) {
      e <- grad_list[[i]]; s <- score_of[[e$label]]
      is_anchor <- i == 1 || i == length(grad_list)
      anchor <- if (i == 1) "\n(Dev anchor)" else if (i == length(grad_list)) "\n(Malignant GCT anchor)" else ""
      gg_phylo(e$tree, col_for2(s), top_pad = if (is_anchor) 0.28 else 0.16) +
        annotate("text", x = 0, y = Inf, hjust = 0, vjust = 1.1, size = 3.9, fontface = "bold",
                 colour = "grey20", label = sprintf("%s  %+.2f%s", pn(e$label), s, anchor))
    })
    # rebuilt rather than re-scaled: the pole labels are annotate() layers with
    # the old green/red baked into them, which a new scale would not touch
    pScale <- ggplot(sc_bar, aes(x, 1, fill = x)) + geom_raster() +
      scale_fill_gradientn(colours = ramp2, guide = "none") +
      annotate("text", x = rng_s[1], y = 1.9, label = "developmental", hjust = 0, vjust = 0,
               size = 3.2, fontface = "bold", colour = GRAD_LO) +
      annotate("text", x = rng_s[2], y = 1.9, label = "cancer-like", hjust = 1, vjust = 0,
               size = 3.2, fontface = "bold", colour = GRAD_HI) +
      scale_y_continuous(limits = c(0.4, 2.6), expand = c(0, 0)) +
      labs(x = "cancer-likeness score", y = NULL) +
      theme_minimal(base_size = 11) +
      theme(axis.text.y = element_blank(), panel.grid = element_blank(),
            axis.title.x = element_text(face = "bold"))
    message("  [ok]   gradient trees + scale bar  -> PAL_GRADIENT_ALT")
  }
}

has_svglite <- requireNamespace("svglite", quietly = TRUE)
if (WANT_SVG && !has_svglite)
  message("note: svglite not installed - falling back to grDevices::svg for .svg output")

# ---- export helper ----------------------------------------------------------
LOG <- list()

strip_tag <- function(p) {
  # only plain ggplots carry a tag we can clear; patchwork composites are left alone
  if (inherits(p, "ggplot") && !inherits(p, "patchwork")) p + labs(tag = NULL) else p
}

ex <- function(plot, name, w, h, note = "") {
  plot <- strip_tag(plot)
  ok <- TRUE; msg <- ""
  tryCatch({
    dev_pdf <- if (isTRUE(capabilities("cairo"))) grDevices::cairo_pdf else grDevices::pdf
    ggsave(file.path(PANELDIR, paste0(name, ".pdf")), plot,
           width = w, height = h, device = dev_pdf, bg = "white")
    ggsave(file.path(PANELDIR, paste0(name, ".png")), plot,
           width = w, height = h, dpi = DPI, bg = "white", limitsize = FALSE)
    if (WANT_SVG) {
      dev_svg <- if (has_svglite) svglite::svglite else grDevices::svg
      ggsave(file.path(PANELDIR, paste0(name, ".svg")), plot,
             width = w, height = h, device = dev_svg, bg = "white")
    }
  }, error = function(e) { ok <<- FALSE; msg <<- conditionMessage(e) })
  LOG[[length(LOG) + 1]] <<- data.frame(panel = name, w = w, h = h,
                                        ok = ok, note = if (ok) note else msg,
                                        stringsAsFactors = FALSE)
  message(sprintf("  [%s] %-34s %s", if (ok) "ok" else "FAIL", name, msg))
}

# =============================================================================
# 1. TREE TOPOLOGY  (developmental vs cancer)  -> manuscript Figure 3
# =============================================================================
message("\n== tree topology panels ==")

# topo_A (cancer-likeness) and topo_C (truncal) are both 3-cohort boxplots placed
# side by side when assembled; export them at identical canvas size with a fixed
# panel aspect ratio so the plot boxes match exactly.
pSpec <- pSpec +
  scale_x_discrete(labels = function(x) sub("^Malignant GCT$", "Malignant\nGCT", sub("^Developmental$", "Dev", x))) +   # avoid label clash
  theme(aspect.ratio = 1.2,
        axis.title   = element_text(size = 20, face = "bold"),
        axis.text.x  = element_text(size = 16),
        axis.text.y  = element_text(size = 19))
ex(pSpec,  "topo_A_cancer_likeness_spectrum", 5.2, 4.8,
   "cancer-likeness score by cohort; size-matched to the truncal panel (topo_C)")

# the three shape metrics: whole strip, and each metric on its own
ex(pMetric, "topo_B_three_metrics_combined", 11.0, 4.2,
   "trunk fraction / gamma / internal-terminal, faceted")

metric_levels <- levels(metric_long$Metric)
slug <- c("Trunk fraction"        = "trunk_fraction",
          "Gamma (Pybus-Harvey)"  = "gamma_pybus_harvey",
          "Internal / terminal"   = "internal_terminal")

one_metric <- function(m) {
  d <- dplyr::filter(metric_long, Metric == m)
  b <- dplyr::filter(brk_metric,  Metric == m)
  ggplot(d, aes(Cohort, value, fill = Cohort)) +
    geom_boxplot(outlier.shape = NA, alpha = .45, width = .62) +
    geom_jitter(shape = 21, colour = "grey25", width = .12, size = 0.9, alpha = .8) +
    geom_segment(data = b, aes(x = x, xend = xend, y = y, yend = y), inherit.aes = FALSE,
                 linewidth = 0.4, colour = "grey20") +
    geom_text(data = b, aes(x = xmid, y = y, label = lab), inherit.aes = FALSE,
              vjust = -0.1, size = 3.1, fontface = "bold") +
    scale_fill_manual(values = if (USE_PAL) PAL_COHORT_ALT3 else PAL_COHORT, guide = "none") +
    scale_x_discrete(labels = function(x) sub("^Malignant GCT$", "Malignant\nGCT", sub("^Developmental$", "Dev", x))) +   # shorten to avoid overlap
    scale_y_continuous(expand = expansion(mult = c(0.03, 0.16))) +
    # metric name on the y-axis (identifies the value); no top title
    labs(x = NULL, y = m) +
    theme(axis.text.x = element_text(angle = 0, hjust = 0.5),
          axis.title  = element_text(size = 16, face = "bold"),
          axis.text   = element_text(size = 13))
}
for (m in metric_levels)
  ex(one_metric(m), paste0("topo_B_metric_", slug[[m]]), 4.4, 4.2, m)

# 2-line y-title + same aspect ratio and canvas as topo_A so the two boxes match
pTrunk <- pTrunk + labs(y = "Truncal length\n(SNVs, log1p)") +
  scale_x_discrete(labels = function(x) sub("^Malignant GCT$", "Malignant\nGCT", sub("^Developmental$", "Dev", x))) +   # avoid label clash
  theme(aspect.ratio = 1.2,
        axis.title   = element_text(size = 20, face = "bold"),
        axis.text.x  = element_text(size = 16),
        axis.text.y  = element_text(size = 19))
ex(pTrunk, "topo_C_truncal_length", 5.2, 4.8,
   "absolute truncal length; size-matched to the cancer-likeness panel (topo_A)")

# representative trees: as a row, and one file per tree
ex(treeRow, "topo_D_representative_trees_row", 9.0, 4.2, "all three trees")
ex(tE1, "topo_D_tree_developmental", 3.2, 4.2, coorens_ex$label)
ex(tE2, "topo_D_tree_teratoma",      3.2, 4.2, tera_ex$label)
ex(tE3, "topo_D_tree_cancer_gct",    3.2, 4.2, oliver_ex$label)

# =============================================================================
# 2. SPATIAL vs HISTOLOGY  -> manuscript Figure 2
# =============================================================================
message("\n== spatial vs histology panels ==")

ex(pScatter,    "spatial_A_phylo_vs_distance",     5.6, 4.6,
   "phylogenetic vs spatial distance, coloured by histological concordance")
ex(pPartition,  "spatial_B_variance_partition",    4.2, 4.6,
   "unique/shared variance: spatial vs histology")
ex(pPerSection, "spatial_C_per_section_betas",     5.6, 5.2,
   "per-section regression coefficients")
ex(pPerm,       "spatial_D_permutation_null",      4.8, 4.2,
   "restricted-permutation null for the spatial-histology difference")

# =============================================================================
# 3. ROBUSTNESS / CONFOUNDERS  -> supplementary
# =============================================================================
message("\n== robustness panels ==")

ex(pSpecFull,  "robust_A_score_per_unit",        6.2, 9.0,
   "cancer-likeness score for every unit")
ex(pTrunkCI,   "robust_B_truncal_length_ci",     6.2, 9.0,
   "absolute truncal length, Poisson 95% CI")
ex(pRelapse,   "robust_C_primary_vs_relapse",    4.2, 4.2,
   "paired primary vs relapse")
ex(pBurden,    "robust_D_score_vs_burden",       4.6, 4.2,
   "score vs per-cut mutation burden")
ex(pDecluster, "robust_E_declustering",          4.2, 4.2,
   "random vs spatially dispersed subsampling")
ex(pRefCmp,    "robust_F_reference_comparison",   11.0, 5.0,
   "cancer-likeness under pooled somatic vs testis-only germ-cell reference")
if (exists("pDisp"))
  ex(pDisp,    "robust_G_cross_section_dispersion", 6.5, 5.0,
     "within-biopsy cancer-likeness: spatially clustered vs across-section dispersed subsamples")

# =============================================================================
# 4. GRADIENT TREES  -> supplementary
# =============================================================================
message("\n== gradient tree panels ==")

ex(pScale, "gradient_colour_scale", 6.0, 1.2, "developmental -> cancer-like scale")

if (exists("grad_plots") && length(grad_plots)) {
  labs_grad <- vapply(grad_list, function(e) e$label, character(1))
  for (i in seq_along(grad_plots)) {
    nm <- gsub("[^A-Za-z0-9]+", "_", labs_grad[i])
    ex(grad_plots[[i]], sprintf("gradient_tree_%02d_%s", i, nm), 2.6, 3.2, labs_grad[i])
  }
}

# =============================================================================
# 5. PALETTE REFERENCE SHEET
#    A swatch sheet of every shared palette, for checking colour consistency
#    against the shared figure palette at a glance.
# =============================================================================
if (USE_PAL) {
  message("\n== palette reference sheet ==")
  pal_list <- list(
    "patient"        = scale_fill_patient,
    "biopsy"         = scale_fill_biopsy,
    "tumour group"   = scale_fill_tumgroup,
    "meiotic error"  = scale_fill_meioticerr,
    "site"           = scale_fill_site,
    "germ layer"     = scale_fill_germ_layer,
    "histology"      = histology_colors,
    "biopsy group"   = biopsy_group_colors,
    "maturity"       = maturity_colors,
    "cohort (trees)" = PAL_COHORT_REF)

  swatch <- do.call(rbind, lapply(names(pal_list), function(nm) {
    p <- pal_list[[nm]]
    data.frame(palette = nm, level = names(p), colour = unname(p),
               idx = seq_along(p), stringsAsFactors = FALSE)
  }))
  swatch$palette <- factor(swatch$palette, levels = names(pal_list))

  pPalette <- ggplot(swatch, aes(idx, 1, fill = colour)) +
    geom_tile(colour = "white", linewidth = 0.6) +
    geom_text(aes(label = paste0(level, "\n", colour)), size = 1.9,
              angle = 90, hjust = 0.5, vjust = 0.5, colour = "grey10") +
    scale_fill_identity() +
    facet_wrap(~palette, ncol = 1, scales = "free_x", strip.position = "left") +
    labs(x = NULL, y = NULL) +
    theme_minimal(base_size = 9) +
    theme(axis.text = element_blank(), panel.grid = element_blank(),
          strip.text.y.left = element_text(angle = 0, face = "bold", hjust = 1),
          strip.placement = "outside")

  ex(pPalette, "_palette_reference", 11, 15, "swatch sheet of all shared palettes")

  write.csv(swatch[, c("palette", "level", "colour")],
            file.path(PANELDIR, "_palette_reference.csv"), row.names = FALSE)
}

# =============================================================================
# summary
# =============================================================================
log_df <- do.call(rbind, LOG)
write.csv(log_df, file.path(PANELDIR, "_panel_manifest.csv"), row.names = FALSE)

cat("\n=====================================================================\n")
cat("Wrote", sum(log_df$ok), "of", nrow(log_df), "panels to:\n  ", PANELDIR, "\n")
cat("Formats per panel: .pdf (vector) .svg (vector) .png (", DPI, " dpi)\n", sep = "")
if (any(!log_df$ok)) {
  cat("\nFAILED panels:\n")
  print(log_df[!log_df$ok, c("panel", "note")], row.names = FALSE)
}
cat("\nManifest: _panel_manifest.csv\n")

if (USE_PAL) cat("
Palette notes
-------------
BLUE and RED are reserved for immature vs mature teratoma in Figure 1, so the
phylogenetics panels avoid both. Replacements are Paul Tol muted colours
(colourblind-safe), defined in palettes.R.

  Figure 2  spatial vs histology      PAL_ROLE_ALT
              Spatial    #AA4499 purple
              Histology  #999933 olive
              Shared     grey70
            panels: pScatter, pPartition, pPerSection

  Figure 3  cohorts                   PAL_COHORT_ALT
              Coorens organ     #44AA99 teal     cool = developmental
              Coorens pan-body  #117733 green
              Teratoma          #333333 charcoal neutral, sits between poles
              Oliver GCT        #E08214 orange   warm = cancer
            panels: pSpec, pMetric, pTrunk, pSpecFull, pTrunkCI
            gradient trees + scale bar use teal -> grey85 -> orange

  Teratoma is charcoal on purpose: the finding is that it lies BETWEEN the
  poles, so putting it on the warm/cool axis would pre-judge the result.

Mapped to the shared palettes:
  pRelapse, pBurden   stage -> biopsy_group_colors
  pDecluster          donor -> scale_fill_patient (had no manual scale before)

Applied elsewhere, not in this script:
  histology_colors and maturity_colors belong on the index-case tree tip labels
  (Figure 2a), produced outside manuscript_figures.R.

STILL TO CHECK: Figure 1 uses green (#32A02D) for GCT_other, while Figure 3
uses green for the developmental references. Same hue, opposite meaning.
Consider recolouring GCT_other in Figure 1, or shifting the developmental
references further toward teal.

See _palette_reference.pdf / .csv for the full swatch sheet.
")
cat("=====================================================================\n")
