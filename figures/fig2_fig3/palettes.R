# =============================================================================
# palettes.R
# -----------------------------------------------------------------------------
# Shared colour palettes for the teratoma manuscript figures.
# Single source of truth so all figure panels use matching colours.
#
# Source this from any figure script:
#     source(file.path(dirname(sys.frame(1)$ofile), "palettes.R"))
# or simply:
#     source("palettes.R")
#
# These palettes are shared across all figure panels; editing them here changes
# every figure that sources this file.
# =============================================================================

scale_fill_patient <- c(
  "PD48838"="orange","PD52560"="yellow3","PD52561"="slateblue1",
  "PD52568"="green4","PD52570"="plum",
  "PD53751"="pink","PD53752"="#FFD8B2FF","PD53753"="green3",
  "PD53754"="sienna1","PD53755"="violetred","PD53756"="#0F6B99FF","PD53757"="gold",
  "PD53758"="#51A3CCFF","PD53760"="grey87","PD53761"="red4","PD55133"="turquoise3",
  "PD55136"="#6551CCFF","PD55138"="slategrey","PD55139"="#7EC3E5FF","PD55140"="#C3E57EFF",
  "PD55141"="red","PD55239"="#B27EBF","PD57058"="navy")

scale_fill_biopsy <- c(
  "PD48838a"="black","PD48838c"="grey33","PD48838d"="grey","PD48838e"="#FFA500",
  "PD48838f"="#FF5F1F","PD48838g"="pink4","PD48838h"="#F53323","PD48838i"="#F57D05",
  "PD52561a"="slateblue1","PD52568a"="green4",
  "PD52570a"="plum","PD53751a"="pink","PD53752a"="#FFD8B2FF","PD53754a"="#A0522D",
  "PD53754c"="#CD853F","PD53755a"="violetred","PD53756a"="#0F6B99FF","PD53757a"="gold",
  "PD53758a"="#51A3CCFF","PD53760a"="#FFD8B2FF","PD53761a"="red4","PD55133a"="turquoise3",
  "PD55136a"="#6551CCFF","PD55138a"="slategrey","PD55139a"="#7EC3E5FF","PD55140a"="#C3E57EFF",
  "PD55141a"="red","PD55239a"="#B27EBF","PD55239c"="#C79FD0","PD57058a"="#000080",
  "PD57058c"="#333399")

scale_fill_tumgroup <- c("Immature_teratoma"="#2F7DB5","Mature_teratoma"="#FC9C9C","GCT_other"="#32A02D")

scale_fill_meioticerr <- c("error_I"="orange","error_II"="seagreen","error_III"="slateblue1",
                           "error_IV"="#E57E7EFF","NA"="lightgray")

scale_fill_site <- c("gonadal"="seagreen","non-gonadal"="#E57E7EFF")

scale_fill_germ_layer <- c("ectoderm"="#7FB1E6","endoderm"="#FFE066","mesoderm"="#F77F87")

histology_colors <- c(
  "epithelium_endoderm"="#BAD97C","epithelium_ectoderm"="#7CD999","neural_mature"="#BBEDEB",
  "neural_intermediate"="royalblue","neural_immature"="navy",
  "neural_immature_with_rosettes"="navy","muscle"="#EF5C5C","cartilage"="pink",
  "stroma"="orange","pilosebaceous_unit"="#A37955","tooth"="#C154C1",
  "struma_ovarii"="plum4","lymphocytes"="mediumpurple1")

biopsy_group_colors <- c("Primary"="#B27EBF","Relapse"="#FDB462","2nd relapse"="#A6D854")

maturity_colors <- c("immature"="navy","mature"="#C7DDF3","intermediate"="royalblue")

# =============================================================================
# Palettes for the phylogenetics panels (Figures 2 and 3)
# -----------------------------------------------------------------------------
# BLUE and RED are reserved: Figure 1 uses them for immature vs mature teratoma
# (scale_fill_tumgroup / maturity_colors), so any blue/red contrast elsewhere
# would read as a maturity contrast. The palettes below therefore avoid both.
#
# Colours are from the Paul Tol "muted" set, which is colourblind-safe.
# =============================================================================

# Figure 2 - variance roles.  Purple vs olive: separated in hue AND lightness,
# so they survive greyscale printing and all three common colourblind types.
PAL_ROLE_ALT <- c(Spatial = "#AA4499", Histology = "#999933", Shared = "grey70")

# Figure 2 - same vs different histology in the pairwise scatter.
PAL_HISTO_ALT <- c("Same histology" = "grey55", "Different histology" = "#999933")

# Figure 3 - reference cohorts, read as a cool-to-warm developmental->cancer axis:
#   both developmental references are cool green/teal, so they group visually
#   Oliver GCT is warm orange - the "cancer" pole without using red
#   Teratoma is neutral charcoal, deliberately NOT on the colour axis, because
#   the finding is that it sits BETWEEN the poles; giving it a warm or cool hue
#   would pre-judge the result the panel is meant to show.
PAL_COHORT_ALT <- c("Coorens organ"    = "#44AA99",
                    "Coorens pan-body" = "#117733",
                    "Teratoma"         = "#333333",
                    "Oliver GCT"       = "#E08214")

# Gradient-tree ramp, matching the Figure 3 poles.
PAL_GRADIENT_ALT <- c("#44AA99", "grey85", "#E08214")

# Superseded originals, kept for reference / rollback.
PAL_COHORT_REF <- c("Coorens organ"="#2CA25F","Coorens pan-body"="#006D2C",
                    "Oliver GCT"="#D1495B","Teratoma"="#3C5488")

# -----------------------------------------------------------------------------
# helper: are all levels in a data column covered by a palette?
# -----------------------------------------------------------------------------
palette_covers <- function(values, palette) {
  v <- unique(as.character(values)); v <- v[!is.na(v)]
  miss <- setdiff(v, names(palette))
  if (length(miss)) attr(miss, "missing") <- miss
  list(ok = length(miss) == 0, missing = miss)
}
