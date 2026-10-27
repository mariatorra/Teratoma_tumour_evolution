Code used to generate the Supplementary Figures of the manuscript
================

Supplementary figures were assembled in Adobe Illustrator. Where a
figure is produced by code elsewhere in this repository, the location is
given instead of a code chunk.

## Supplementary Figure 1 - Histology and spatial distances between microbiopsies

Code:
[`fig2_fig3/build_supp_figure.py`](../fig2_fig3/build_supp_figure.py)
(requires the .ndpi whole-slide images, available under managed access).
Output: `supplementary_histology_matrices.pdf`.

## Supplementary Figure 2 - SBS96 mutational spectra of unique variants per patient

Unique variants per patient (all variants passing filtering, merged
across each patient’s microbiopsies) were compiled and converted to an
SBS96 matrix with SigProfilerMatrixGenerator (see `03_signatures/`),
then plotted with SigProfilerPlotting.

``` python
import sigProfilerPlotting as sigPlt

matrix_path = "path/to/teratoma_xpat.SBS96.all"   # SigProfilerMatrixGenerator output: unique variants per patient
output_path = "./"                                  # output directory
project     = "teratoma_xpat"                       # project name used in the output file names
plot_type   = "96"
sigPlt.plotSBS(matrix_path, output_path, project, plot_type, percentage=False)
```

## Supplementary Figure 3 - Mutational signature activities across microbiopsies

Relative (a) and absolute (b) signature contributions for microbiopsies
with ≥50 assigned substitutions.

``` r
library(tidyverse)
library(dplyr)
library(cowplot)
library(patchwork)
select<-dplyr::select

histology_colors <- c("epithelium_endoderm" = "#bad97c", "epithelium_ectoderm" = "#7cd999", "neural_mature" = "#bbedeb","neural_intermediate" = "royalblue", "neural_immature" = "navy","neural_immature_with_rosettes" = "navy", "muscle" = "#EF5C5C", "cartilage" = "pink","stroma" = "orange", "pilosebaceous_unit"="#a37955", "tooth" ="#C154C1",  "struma_ovarii"="plum4", "choroid_plexus"="#008B8B")


# Input: metadata = Supplementary Table 2 + sigs = Supplementary Table 4

metadata <- metadata %>% mutate(histology_level2 = if_else(histology_level2 == "neural", paste0(histology_level2, "_", lcm_cut_maturity), histology_level2)) %>% mutate(histology_level2 = if_else(histology_level2 == "epithelium", paste0(histology_level2, "_", histology_level1), histology_level2)) 

sigOrder <- c("SBS1", "SBS5", "SBS8" , "SBS31" ,"SBS34", "SBS35", "SBS39")

sigs <- sigs %>% rowwise(Samples) %>% dplyr::mutate(totalVars = sum(c(SBS1, SBS5,SBS8,SBS31, SBS34, SBS35, SBS39))) %>% filter(totalVars>=50) %>% ungroup() %>%
  dplyr::mutate(across(matches("SBS"), ~ .x/totalVars)) %>%
  dplyr::rename(sample_id = Samples) %>%
  pivot_longer(cols = matches("SBS"), names_to = "sig", values_to = "sigCount") %>%
  dplyr::mutate(sig = fct_relevel(sig, rev(sigOrder)), patient_id=substr(sample_id,1,7))

sigs$sample_id <- str_replace(sigs$sample_id, pattern = "_sbs91_filtered_8bp", replacement = "")
sigs <- sigs %>% filter(sample_id %in% metadata$sample_id)
meta <- metadata %>% filter(sample_id %in% sigs$sample_id)

sig_data <- sigs %>%
  left_join(meta %>% dplyr::select(sample_id, tumour_group_level1, histology_level2, lcm_cut_maturity, biopsy_collection_posterior_to_chemo), by = "sample_id") %>%
  mutate(
    tumour_group_level1 = factor(tumour_group_level1, levels = c("Immature_teratoma", "Mature_teratoma")),
    histology_level2 = factor(histology_level2, levels = c("epithelium_endoderm", "epithelium_ectoderm", "pilosebaceous_unit", "tooth", "neural_mature" ,"neural_intermediate" , "choroid_plexus","neural_immature" ,"neural_immature_with_rosettes" , "muscle" , "cartilage" ,"stroma", "struma_ovarii")),
    lcm_cut_maturity = factor(lcm_cut_maturity, levels = c("immature_with_rosettes","immature", "intermediate", "mature"))
  ) 

sample_order <- sig_data %>% distinct(sample_id, tumour_group_level1, histology_level2, lcm_cut_maturity) %>% arrange(tumour_group_level1, histology_level2, lcm_cut_maturity) %>% pull(sample_id)
sig_data$sample_id <- factor(sig_data$sample_id, levels = sample_order)

# Absolute-burden data (same samples, same order, raw counts). Reload sigs before this step.
sig_abs <- sigs %>% rowwise(Samples) %>% dplyr::mutate(totalVars = sum(c(SBS1, SBS5,SBS8,SBS31, SBS34, SBS35, SBS39))) %>% filter(totalVars>=50) %>% ungroup() %>% select(-totalVars) %>%
  dplyr::rename(sample_id = Samples)
sig_abs$sample_id <- str_replace(sig_abs$sample_id, pattern = "_sbs91_filtered_8bp", replacement = "")
sig_abs <- sig_abs %>% filter(sample_id %in% sample_order) %>%
  pivot_longer(cols = c(SBS1, SBS5, SBS8, SBS31, SBS34, SBS35, SBS39), names_to = "sig", values_to = "sigCount") %>%
  mutate(sig = fct_relevel(sig, rev(sigOrder)), sample_id = factor(sample_id, levels = sample_order))

# Publication settings
base_family <- "Helvetica"
base_size   <- 8
no_us <- function(x) gsub("_", " ", x)

sig_fill <- scale_fill_manual(
  values = c("SBS1" = "#2E5F7F", "SBS5" = "#ADC9E9", "SBS8" = "darkgreen",
             "SBS31" = "#491A48", "SBS34" = "#BEE4A8", "SBS35" = "pink2", "SBS39" = "ivory4"),
  breaks = sigOrder, limits = sigOrder, name = "Signature")

# Proportions bar
pBar <- sig_data %>%
  ggplot(aes(x = sample_id, y = sigCount, fill = sig)) +
  geom_bar(stat = "identity") +
  sig_fill +
  scale_x_discrete(expand = expansion(0)) +
  scale_y_continuous(expand = expansion(0)) +
  labs(y = "Signature proportion") +
  theme_minimal(base_size = base_size, base_family = base_family) +
  theme(
    axis.text.x = element_blank(), axis.ticks.x = element_blank(),
    axis.text.y = element_text(size = base_size),
    axis.title.x = element_blank(),
    axis.title.y = element_text(size = base_size),
    panel.grid = element_blank(), legend.position = "none"
  )

# Absolute-burden bar (same sample order)
pBarAbs <- sig_abs %>%
  ggplot(aes(x = sample_id, y = sigCount, fill = sig)) +
  geom_bar(stat = "identity") +
  sig_fill +
  scale_x_discrete(expand = expansion(0)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
  labs(y = "Mutation burden") +
  theme_minimal(base_size = base_size, base_family = base_family) +
  theme(
    axis.text.x = element_blank(), axis.ticks.x = element_blank(),
    axis.text.y = element_text(size = base_size),
    axis.title.x = element_blank(),
    axis.title.y = element_text(size = base_size),
    panel.grid = element_blank(), legend.position = "none"
  )

# Chemo annotation: dark grey = Yes, light grey = No
pAnnot0 <- sig_data %>%
  distinct(sample_id, biopsy_collection_posterior_to_chemo) %>%
  mutate(sample_id = factor(sample_id, levels = sample_order)) %>%
  ggplot(aes(x = sample_id, y = 1, fill = biopsy_collection_posterior_to_chemo)) +
  geom_tile(width = 1) +
  scale_fill_manual(values = c("Y" = "#595959", "N" = "#D9D9D9"),
                    labels = c(Y = "Yes", N = "No"), na.value = "grey90",
                    name = "Biopsy collection posterior to chemo") +
  coord_cartesian(expand = FALSE) +
  theme_void(base_family = base_family) + theme(legend.position = "none")

pAnnot1 <- sig_data %>%
  distinct(sample_id, tumour_group_level1) %>%
  mutate(sample_id = factor(sample_id, levels = sample_order)) %>%
  ggplot(aes(x = sample_id, y = 1, fill = tumour_group_level1)) +
  geom_tile(width = 1) +
  scale_fill_manual(values = c("Immature_teratoma" = "#2C69B0", "Mature_teratoma" = "#E28A8A"),
                    labels = no_us, name = "Tumour group") +
  coord_cartesian(expand = FALSE) +
  theme_void(base_family = base_family) + theme(legend.position = "none")

pAnnot2 <- sig_data %>%
  distinct(sample_id, histology_level2) %>%
  mutate(sample_id = factor(sample_id, levels = sample_order)) %>%
  ggplot(aes(x = sample_id, y = 1, fill = histology_level2)) +
  geom_tile(width = 1) +
  scale_fill_manual(values = histology_colors, labels = no_us, name = "Histology") +
  coord_cartesian(expand = FALSE) +
  theme_void(base_family = base_family) + theme(legend.position = "none")

# Main plot: tumour group, histology, chemo, proportions bar, absolute bar
final_plot <- (pAnnot1 / pAnnot2 / pAnnot0 / pBar / pBarAbs) +
  plot_layout(heights = c(0.04, 0.04, 0.04, 0.44, 0.44)) +
  plot_annotation(theme = theme(plot.margin = margin()))

# --- Legends, stacked vertically, saved separately ---
leg_theme <- theme(
  legend.position = "right",
  legend.title = element_text(size = base_size, face = "bold", family = base_family),
  legend.text  = element_text(size = base_size, family = base_family),
  legend.key.size = unit(0.35, "cm")
)
get_leg <- function(p) {
  g <- ggplotGrob(p + leg_theme)
  idx <- grep("guide-box", g$layout$name)
  for (i in idx) {
    gb <- g$grobs[[i]]
    if (!inherits(gb, "zeroGrob") && length(gb$grobs) > 0) return(gb)
  }
  g$grobs[[idx[1]]]
}
legend_plot <- cowplot::plot_grid(
  get_leg(pAnnot1), get_leg(pAnnot2), get_leg(pAnnot0), get_leg(pBar),
  ncol = 1, rel_heights = c(2, 13, 2, 7)
)

library(svglite)
ggsave("./sigs_final_plot_proportions.svg", final_plot, width = 24.5, height = 18, units = "cm", device = svglite)
ggsave("./legend_final_plot_proportions.svg",legend_plot, width = 5, height = 14, units = "cm", device = svglite)
```

## Supplementary Figure 4 - Allele-specific copy-number profiles by inferred meiotic error

``` r
library(tidyverse)
library(patchwork)
library(svglite)
library(circlize)  # hg19 chromosome lengths only

cn_dir <- "./" #hmf purple pipeline output
outdir <- "./"

##tunables
Y_MIN <- -0.5; Y_MAX <- 3
OFF   <- 0.08
LWD_SEG <- 1.1
COL_MAJOR <- "#c44e52"; COL_MINOR <- "#3a7cc4"
CHR_TXT <- 5          
FIG_W <- 7.9; FIG_H <- 9.3   

err_col   <- c(error_I="orange", error_II="seagreen", error_III="slateblue1", error_IV="#E57E7EFF")
err_label <- c(error_I="Error I", error_II="Error II", error_III="Error III", error_IV="Error IV")

## patient dictionary 
pd2name <- c(
  PD48838="IT_index",
  PD53751="IT01", PD53752="IT02", PD52568="IT03", PD53755="IT04", PD53756="IT05",
  PD53761="IT06", PD52561="IT07", PD53757="IT08", PD53758="IT09", PD53760="IT10",
  PD55239="IT11", PD53754="IT12", PD57058="IT13",
  PD55139="MT01", PD52570="MT02", PD55138="MT03", PD55140="MT04", PD55141="MT05",
  PD55136="MT06", PD55133="MT07")
clean_name <- function(x) gsub("_", " ", x)

## representative example per patient, grouped by error
examples <- tibble(
  error  = c(rep("error_I", 5), rep("error_II", 4), rep("error_III", 4), rep("error_IV", 7)),
  sample = c("PD52561a_lo0020","PD53760a_lo0026","PD53754a_lo0016","PD48838a_lo0002","PD52570a_lo0001",
             "PD53757a_lo0004","PD55138a_lo0010","PD55136a_lo0003","PD55133a_lo0049",
             "PD53761a_lo0011","PD53758a_lo0028","PD55239a_lo0003","PD57058a_lo0002",
             "PD53751a_lo0008","PD53752a_lo0026","PD52568a_lo0007","PD53755a_lo0026",
             "PD53756a_lo0004","PD55139a_lo0002","PD55140a_lo0002")) %>%
  mutate(pd    = sub("a_.*", "", sample),
         title = clean_name(pd2name[pd]),
         file  = paste0(cn_dir, pd, "-", sample, ".purple.cnv.somatic.tsv"))

if (any(is.na(examples$title))) message("PD missing from dictionary: ",
    paste(examples$sample[is.na(examples$title)], collapse = ", "))
examples$exists <- file.exists(examples$file)
if (any(!examples$exists)) message("Missing files:\n", paste(examples$sample[!examples$exists], collapse = "\n"))

##hg19 autosome coordinates (no sex chr)
chr_order  <- paste0("chr", 1:22)
cytoband   <- read.cytoband(species = "hg19")$df
chr_len    <- tapply(cytoband$V3, cytoband$V1, max)[chr_order]
offset     <- setNames(cumsum(c(0, head(as.numeric(chr_len), -1))), chr_order)
genome_len <- sum(as.numeric(chr_len))
chr_bg <- tibble(chr = chr_order, xmin = offset, xmax = offset + as.numeric(chr_len),
                 mid = offset + as.numeric(chr_len)/2, band = rep(c(0, 1), length.out = length(chr_order)))

## read one sample into cumulative-coordinate segments
read_cnv <- function(f) {
  read.delim(f, stringsAsFactors = FALSE) %>%
    filter(method != "STRUCTURAL_VARIANT") %>%
    mutate(chr = paste0("chr", chromosome)) %>%
    filter(chr %in% chr_order) %>%
    transmute(chr, gstart = offset[chr] + start, gend = offset[chr] + end,
              major = copyNumber - minorAlleleCopyNumber, minor = minorAlleleCopyNumber)
}
segs <- examples %>% mutate(data = map(file, read_cnv))

## one CN panel 
make_panel <- function(df, ttl, show_x) {
  ggplot() +
    geom_rect(data = filter(chr_bg, band == 1),
              aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf), fill = "grey95") +
    geom_vline(xintercept = c(offset, genome_len), colour = "grey80", linewidth = 0.2) +
    geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.2) +
    geom_segment(data = df, aes(x = gstart, xend = gend, y = major + OFF, yend = major + OFF),
                 colour = COL_MAJOR, linewidth = LWD_SEG) +
    geom_segment(data = df, aes(x = gstart, xend = gend, y = minor - OFF, yend = minor - OFF),
                 colour = COL_MINOR, linewidth = LWD_SEG) +
    scale_x_continuous(limits = c(0, genome_len), expand = c(0, 0),
                       breaks = if (show_x) chr_bg$mid else NULL,
                       labels = if (show_x) gsub("chr", "", chr_order) else NULL) +
    scale_y_continuous(breaks = 0:2, expand = c(0, 0)) +
    coord_cartesian(ylim = c(Y_MIN, Y_MAX)) +
    labs(x = NULL, y = NULL, title = ttl) +
    theme_minimal(base_size = 7) +
    theme(plot.title = element_text(size = 8.5, face = "bold", hjust = 0, margin = margin(b = 1)),
          panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
          panel.grid.major.y = element_line(linewidth = 0.15, colour = "grey88"),
          panel.border = element_rect(colour = "grey70", fill = NA, linewidth = 0.4),
          axis.text.x = if (show_x) element_text(size = CHR_TXT) else element_blank(),
          axis.text.y = element_text(size = 7),
          plot.margin = margin(2, 5, 2, 3))
}

##coloured section header
make_header <- function(er) {
  ggplot() +
    annotate("text", x = 0, y = 0, label = err_label[er], hjust = 0, vjust = 0.5,
             colour = err_col[er], fontface = "bold", size = 4.2) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    scale_y_continuous(limits = c(-1, 1), expand = c(0, 0)) +
    theme_void()
}

## build each group's panels (chr axis on its last panel)
build_group <- function(er) {
  g <- segs %>% filter(error == er); n <- nrow(g)
  lapply(seq_len(n), function(j) make_panel(g$data[[j]], g$title[j], show_x = (j == n)))
}
pI <- build_group("error_I"); pII <- build_group("error_II")
pIII <- build_group("error_III"); pIV <- build_group("error_IV")
sp <- function() plot_spacer()

## developmental order IV -> I -> II -> III, balanced across two columns
H_HEADER <- 0.32; H_PANEL <- 1.0
hv_L <- c(H_HEADER, rep(H_PANEL, 7), H_HEADER, rep(H_PANEL, 4))
hv_R <- c(H_HEADER, rep(H_PANEL, 5), H_HEADER, rep(H_PANEL, 4), H_PANEL, H_PANEL)
left_list  <- c(list(make_header("error_IV")), pIV,
                list(make_header("error_II")),  pII)
right_list <- c(list(make_header("error_I")),   pI,
                list(make_header("error_III")), pIII, list(sp(), sp()))

colL  <- wrap_plots(left_list,  ncol = 1, heights = hv_L)
colR  <- wrap_plots(right_list, ncol = 1, heights = hv_R)
final <- wrap_plots(list(colL, colR), ncol = 2)

## export (vector SVG, portrait, one page)
outfile <- paste0(outdir, "meiotic_errors_by_patient.svg")
svglite(outfile, width = FIG_W, height = FIG_H)
print(final)
dev.off()
file.exists(outfile)
```

## Supplementary Figure 5 - Inference of meiotic error types

1)  Median LOH (%) per autosome for each teratoma, with the median
    across autosomes shown in the bar on the right (b) Centromeric LOH
    status per autosome, classified as diploid (heterozygous), LOH,
    ambiguous (LOH on one side of the centromere only) or discordant
    across samples. Inputs (`xpat_LOH.csv`, `xpat_LOH_chr.csv`,
    `xpat_centromere.csv`) are produced in `02_copy_number_cnLOH/`.

``` r
library(ComplexHeatmap)
library(tidyverse)
library(circlize)
library(svglite)

in_dir  <- "path/to/loh_meiotic_errors_analysis/"   # xpat_*.csv, produced in 02_copy_number_cnLOH/
outdir  <- "./"

## tunables 
ROW_FS <- 9; COL_FS <- 9; TITLE_FS <- 11; LEG_FS <- 8
FIG_W <- 8.5; FIG_H <- 9.5
PANEL_GAP <- unit(14, "mm")
LOH_TITLE  <- "Median LOH per chromosome (%)"
CENT_TITLE <- "Centromere involvement"   
INCLUDE_BARPLOT <- TRUE
missing_patients <- c("PD52568", "PD53751")   # no LOH detected (absent from the LOH tables; checked in ASCAT) -> filled with 0
chr_order <- as.character(1:22)               # autosomes only (X/Y dropped)

cohort <- c("PD48838", "PD53751", "PD53752", "PD52568", "PD53755", "PD53756", "PD53761",
            "PD52561", "PD53757", "PD53758", "PD53760", "PD55239", "PD53754", "PD57058",
            "PD55139", "PD52570", "PD55138", "PD55140", "PD55141", "PD55136", "PD55133")

## centromere category 
cent_levels <- c("0", "0.5", "1", "B")
cent_cols   <- c("0" = "white", "0.5" = "#A9D0F5", "1" = "navy", "B" = "lightgrey")
cent_labels <- c("0"   = "Diploid (heterozygous)",
                 "0.5" = "Ambiguous (one side only)",
                 "1"   = "LOH",
                 "B"   = "Discordant across samples")
CENT_LEGEND_TITLE <- "Centromere call"

##patient dictionary
pd2name <- c(
  PD48838="IT_index",
  PD53751="IT01", PD53752="IT02", PD52568="IT03", PD53755="IT04", PD53756="IT05",
  PD53761="IT06", PD52561="IT07", PD53757="IT08", PD53758="IT09", PD53760="IT10",
  PD55239="IT11", PD53754="IT12", PD57058="IT13",
  PD55139="MT01", PD52570="MT02", PD55138="MT03", PD55140="MT04", PD55141="MT05",
  PD55136="MT06", PD55133="MT07")
clean_name <- function(ids) {
  nm <- pd2name[ids]; miss <- is.na(nm)
  if (any(miss)) message("PD not in dictionary: ", paste(ids[miss], collapse = ", "))
  nm[miss] <- ids[miss]
  gsub("_", " ", unname(nm))
}

## colours
blue_colors <- colorRamp2(seq(0, 100, by = 10),
                          colorRampPalette(c("white", "#A9D0F5", "#4B9CD3", "navy"))(11))

border_fun <- function(j, i, x, y, width, height, fill)
  grid::grid.rect(x, y, width, height, gp = grid::gpar(col = "black", fill = NA, lwd = 0.5))

## LOH per-chromosome matrix (+ per-patient autosome summary) 
loh_tl <- read.csv(paste0(in_dir, "xpat_LOH.csv"))
loh_tl <- bind_rows(loh_tl, tibble(patient_id = missing_patients)) %>%
  mutate(across(where(is.numeric), ~replace_na(.x, 0)))
loh_chr <- read.csv(paste0(in_dir, "xpat_LOH_chr.csv")) %>% filter(!chromosome %in% c("X", "Y"))
loh_chr <- bind_rows(loh_chr, expand.grid(
  patient_id = setdiff(missing_patients, unique(loh_chr$patient_id)),
  chromosome = unique(loh_chr$chromosome), stringsAsFactors = FALSE) %>%
  mutate(mean_LOH = 0, median_LOH = 0))

loh_wide <- left_join(loh_chr, loh_tl, by = "patient_id") %>%
  dplyr::select(patient_id, chromosome, median_LOH, autosome_LOH_median) %>%
  mutate(chromosome = factor(chromosome, levels = chr_order)) %>%
  pivot_wider(names_from = chromosome, values_from = median_LOH) %>%
  column_to_rownames("patient_id")
loh_bar  <- loh_wide[["autosome_LOH_median"]]; names(loh_bar) <- rownames(loh_wide)
loh_body <- as.matrix(loh_wide[, intersect(chr_order, colnames(loh_wide))])

## centromere matrix 
cent <- read.csv(paste0(in_dir, "xpat_centromere.csv")) %>% filter(!chromosome %in% c("X", "Y"))
cent <- cent %>% mutate(values = as.character(values))
cent <- bind_rows(cent, expand.grid(
  patient_id = missing_patients, chromosome = unique(cent$chromosome),
  stringsAsFactors = FALSE) %>% mutate(values = "0"))
cent_mat <- cent %>%
  mutate(chromosome = factor(chromosome, levels = chr_order)) %>%
  pivot_wider(names_from = chromosome, values_from = values) %>%
  column_to_rownames("patient_id") %>% as.matrix()
cent_mat <- cent_mat[, intersect(chr_order, colnames(cent_mat))]

## flag any centromere code not covered by the legend
extra <- setdiff(unique(as.vector(cent_mat)), c(cent_levels, NA))
if (length(extra)) message("Centromere codes not in legend: ", paste(extra, collapse = ", "))

## restrict to the final cohort (the centromere panel follows via the shared row order below)
loh_body <- loh_body[rownames(loh_body) %in% cohort, , drop = FALSE]

## cluster patients by LOH profile and reuse this order for both panels
loh_clust <- Heatmap(loh_body, col = blue_colors, cluster_rows = TRUE,
                     cluster_columns = FALSE, column_order = chr_order)
pdf(NULL); loh_clust <- draw(loh_clust); ord_idx <- row_order(loh_clust); dev.off()
ord_names <- rownames(loh_body)[ord_idx]

common <- intersect(ord_names, rownames(cent_mat))
if (length(setdiff(ord_names, common))) message("In LOH but not centromere: ", paste(setdiff(ord_names, common), collapse = ", "))
if (length(setdiff(rownames(cent_mat), ord_names))) message("In centromere but not LOH: ", paste(setdiff(rownames(cent_mat), ord_names), collapse = ", "))
ord_names <- ord_names[ord_names %in% common]

loh_body <- loh_body[ord_names, , drop = FALSE]
loh_bar  <- loh_bar[ord_names]
cent_mat <- cent_mat[ord_names, , drop = FALSE]
disp <- clean_name(ord_names)
rownames(loh_body) <- disp; rownames(cent_mat) <- disp

##top panel: %LOH 
right_ann <- if (INCLUDE_BARPLOT) rowAnnotation(
  `Autosome LOH` = anno_barplot(loh_bar, border = FALSE, gp = gpar(fill = "#4444AA"),
                                axis_param = list(side = "bottom"), width = unit(2, "cm"))) else NULL
ht_loh <- Heatmap(
  loh_body, name = "LOH (%)", col = blue_colors, na_col = "lightgrey",
  cluster_rows = FALSE, cluster_columns = FALSE, column_order = chr_order,
  row_names_gp = gpar(fontsize = ROW_FS), column_names_gp = gpar(fontsize = COL_FS),
  show_column_names = FALSE,
  column_title = LOH_TITLE, column_title_side = "top",
  column_title_gp = gpar(fontsize = TITLE_FS, fontface = "bold"),
  right_annotation = right_ann, cell_fun = border_fun,
  heatmap_legend_param = list(title_gp = gpar(fontsize = LEG_FS, fontface = "bold"),
                              labels_gp = gpar(fontsize = LEG_FS)))

## bottom panel: centromere
ht_cent <- Heatmap(
  cent_mat, name = "Status", col = cent_cols, na_col = "lightgrey",
  cluster_rows = FALSE, cluster_columns = FALSE, column_order = chr_order,
  row_names_gp = gpar(fontsize = ROW_FS), column_names_gp = gpar(fontsize = COL_FS),
  show_column_names = TRUE, column_names_side = "bottom",
  cell_fun = border_fun,
  show_heatmap_legend = FALSE)   # suppress default and use custom labelled legend below

## custom discrete legend with named categories
cent_legend <- Legend(
  title = CENT_LEGEND_TITLE,
  at = cent_levels, labels = cent_labels[cent_levels],
  legend_gp = gpar(fill = cent_cols[cent_levels]),
  border = "black",
  title_gp = gpar(fontsize = LEG_FS, fontface = "bold"),
  labels_gp = gpar(fontsize = LEG_FS))

## stack with an explicit gap; add centromere legend; write 2nd title into the gap 
outfile <- paste0(outdir, "S5_LOH_centromere_heatmaps.svg")
svglite(outfile, width = FIG_W, height = FIG_H)
draw(ht_loh %v% ht_cent, merge_legends = TRUE, ht_gap = PANEL_GAP,
     annotation_legend_list = list(cent_legend))
decorate_heatmap_body("Status", {
  grid.text(CENT_TITLE, x = unit(0.5, "npc"), y = unit(1, "npc") + unit(4, "mm"),
            just = c("centre", "bottom"),
            gp = gpar(fontsize = TITLE_FS, fontface = "bold"))
}, slice = 1)
dev.off()
file.exists(outfile)
```

## Supplementary Figure 6 - Recurrent copy-neutral LOH

Code: \[`02_copy_number_cnLOH/`\], section 9 (output:
`fig_paper_CN_LOH_patient_recurrence_filtered.pdf`). The enrichment test
results are written to `stageA_cnloh_significant_bins.tsv`.

## Supplementary Figure 7 - Telomere length in immature and mature teratomas

``` r
library(dplyr)
library(lme4)
library(lmerTest)
library(ggplot2)
library(svglite)

#Input
#metadata: ST2 metadata

## Load data
metadata <- metadata %>% filter(!is.na(finalTelomereLength), patient_id != "PD55141", !sample_id %in% c( "PD48838g_lo0047", "PD48838f_lo0041")) %>% mutate(histology_level2 = if_else(histology_level2 == "neural", paste0(histology_level2, "_", lcm_cut_maturity), histology_level2), histology_level2 = if_else(histology_level2 == "epithelium", paste0(histology_level2, "_", histology_level1), histology_level2)) #PD55141 excluded due being MMGCT. 

## cut-level frame (one row per sample; patient_id kept for the random effect) 
cut <- metadata %>% filter(!is.na(histology_level2)) %>% mutate(tumour_group_level1 = factor(tumour_group_level1, levels = c("Immature_teratoma", "Mature_teratoma")), histology_level2 = factor(histology_level2))

## MATURITY effect on telomere length, patient as random effect
m_noage <- lmer(finalTelomereLength ~ tumour_group_level1 + (1 | patient_id), data = cut)
m_age   <- lmer(finalTelomereLength ~ tumour_group_level1 + age_numeric + (1 | patient_id), data = cut)

b_noage <- fixef(m_noage)["tumour_group_level1Mature_teratoma"]
p_noage <- anova(m_noage)["tumour_group_level1", "Pr(>F)"]
b_age   <- fixef(m_age)["tumour_group_level1Mature_teratoma"]
p_age   <- anova(m_age)["tumour_group_level1", "Pr(>F)"]
p_ageterm <- anova(m_age)["age_numeric", "Pr(>F)"]
n_pat <- dplyr::n_distinct(cut$patient_id); n_cut <- nrow(cut)

cat(sprintf(
  "Maturity effect on telomere length (linear mixed model, %d cuts from %d patients, patient as random effect): mature teratomas had shorter telomeres than immature (%.0f bp, p = %.3f). After adjusting for age the effect was similar in magnitude but no longer significant (%.0f bp, p = %.3f), and age was not independently associated (p = %.3f).\n\n",
  n_cut, n_pat, b_noage, p_noage, b_age, p_age, p_ageterm))

box_cols <- c(Immature_teratoma = "#6BAED6", Mature_teratoma = "#FD8D3C")
lab_grp  <- c(Immature_teratoma = "IT", Mature_teratoma = "MT")

pdat <- cut %>% mutate(group = factor(tumour_group_level1, levels = names(box_cols)),
                       tel_kb = finalTelomereLength / 1000)
pat_med <- pdat %>% group_by(group, patient_id) %>%
  summarise(tel_kb = median(tel_kb), .groups = "drop")

p_tel <- ggplot(pdat, aes(group, tel_kb)) +
  geom_boxplot(aes(fill = group), outlier.shape = NA, alpha = 0.5, width = 0.6) +
  geom_jitter(width = 0.18, size = 1.5, alpha = 0.5, colour = "grey55") +
  geom_point(data = pat_med, position = position_jitter(width = 0.10, seed = 1),
             size = 2.8, colour = "black") +
  scale_fill_manual(values = box_cols, guide = "none") +
  scale_x_discrete(labels = lab_grp) +
  labs(x = NULL, y = "Telomere length (kb)") +
  theme_bw(base_size = 14) +
  theme(axis.text = element_text(size = 13), axis.title = element_text(size = 15))
print(p_tel)
ggsave(file.path("./telomere_maturity.svg"), p_tel, width = 5, height = 5.5, device = svglite::svglite)
```

## Supplementary Figure 8 - Phylogenetic trees of individual teratomas

This code plots trees generated as described in \[`04_phylogenetics/`\]

``` r
library(dplyr)
library(ape)
library(ggtree)
library(treeio)
library(ggplot2)
library(patchwork)
library(svglite)
library(purrr)
#Input
#tree_dir: directory with sequoia outputs
#meta_path: metadata ST2

## tunables 
NCOL     <- 4          # panels per row
TIP_SIZE <- 3          # coloured tip dot size
PID_FS   <- 9          # patient-id label size (pt)
AXIS_FS  <- 8          # x-axis (number of mutations) text size
FIG_W <- 8.0; FIG_H <- 10.0     # A4-ish
INDEX_PID <- "PD48838"          # index patient -> main figure, excluded here

## histology colours 
histology_colors <- c(
  "epithelium_endoderm" = "#bad97c", "epithelium_ectoderm" = "#7cd999",
  "neural_mature" = "#bbedeb", "neural_intermediate" = "royalblue",
  "neural_immature" = "navy", "neural_immature_with_rosettes" = "navy",
  "muscle" = "#EF5C5C", "cartilage" = "pink", "stroma" = "orange",
  "pilosebaceous_unit" = "#a37955", "tooth" = "#C154C1",
  "struma_ovarii" = "plum4", "choroid_plexus"="#008B8B")

## patient dictionary (PD -> display name, no underscores) 
pd2name <- c(
  PD48838="IT_index",
  PD53751="IT01", PD53752="IT02", PD52568="IT03", PD53755="IT04", PD53756="IT05",
  PD53761="IT06", PD52561="IT07", PD53757="IT08", PD53758="IT09", PD53760="IT10",
  PD55239="IT11", PD53754="IT12", PD57058="IT13",
  PD55139="MT01", PD52570="MT02", PD55138="MT03", PD55140="MT04", PD55141="MT05",
  PD55136="MT06", PD55133="MT07")
clean_name <- function(id) {
  nm <- pd2name[id]; if (is.na(nm)) { message("PD not in dictionary: ", id); nm <- id }
  gsub("_", " ", unname(nm))
}

## metadata (same derivation of histology_level2 as original)
metadata <- read.csv(meta_path) %>%
  mutate(histology_level2 = if_else(histology_level2 == "neural",
                                    paste0(histology_level2, "_", lcm_cut_maturity), histology_level2),
         histology_level2 = if_else(histology_level2 == "epithelium",
                                    paste0(histology_level2, "_", histology_level1), histology_level2))

## list trees, drop index, order by dictionary name (IT01, IT02, ... then MT..) 
trees <- list.files(tree_dir, pattern = "_tree_with_branch_length.tree",
                    recursive = TRUE, full.names = TRUE)
tree_tbl <- tibble(file = trees,
                   pid  = sub(".*/(PD[0-9]+)/.*", "\\1", trees)) %>%
  filter(pid != INDEX_PID) %>%
  mutate(name = vapply(pid, clean_name, character(1))) %>%
  arrange(name)                                 

## one tree panel: coloured tips only, patient id top-left, no sample labels
make_tree <- function(file, pid, name) {
  meta_patient <- metadata %>% filter(patient_id == pid)
  tr <- read.tree(file)
  d  <- ggtree(tr)$data %>%
    left_join(meta_patient %>% dplyr::select(sample_id, histology_level2),
              by = c("label" = "sample_id"))
  xr <- diff(range(d$x, na.rm = TRUE)); xmax <- max(d$x, na.rm = TRUE)
  ntip <- sum(d$isTip, na.rm = TRUE)
  ggtree(tr) %<+% d +
    geom_tree(linewidth = 0.3) +
    geom_point2(aes(subset = isTip, color = histology_level2), size = TIP_SIZE) +
    scale_color_manual(values = histology_colors, na.translate = FALSE, drop = TRUE) +
    annotate("text", x = 0, y = ntip + 0.9, label = name, hjust = 0, vjust = 1,
             fontface = "bold", size = PID_FS / .pt) +
    coord_cartesian(xlim = c(0, xmax + 0.05 * xr),
                    ylim = c(1, ntip + 1.4), clip = "off") +
    theme_tree2() +
    theme(axis.text.x = element_text(size = AXIS_FS), legend.position = "none",
          plot.margin = margin(10, 4, 2, 3))
}

panels <- pmap(list(tree_tbl$file, tree_tbl$pid, tree_tbl$name), make_tree)

## tile panels, export vector SVG on one page
final <- wrap_plots(panels, ncol = NCOL)

outfile <- "all_patient_trees_autosomes.svg"
svglite(outfile, width = FIG_W, height = FIG_H)
print(final)
dev.off()
file.exists(outfile)
```

## Supplementary Figures 9 and 10 - Spatial and tree-shape analyses

Code: [`fig2_fig3/export_panels.R`](../fig2_fig3/export_panels.R) (runs
`manuscript_figures.R` automatically). See
[`fig2_fig3/README.md`](../fig2_fig3/README.md) for inputs.

| Figure | Panel | Output file (in `figures_output/panels/`) |
|--------|-------|-------------------------------------------|
| S9     | a     | `spatial_D_permutation_null`              |
| S9     | b     | `spatial_C_per_section_betas`             |
| S10    | a–c   | `topo_B_metric_*`                         |
| S10    | d     | `robust_A_score_per_unit`                 |
| S10    | e     | `robust_B_truncal_length_ci`              |
| S10    | f     | `robust_C_primary_vs_relapse`             |
| S10    | g     | `robust_D_score_vs_burden`                |
| S10    | h     | `robust_E_declustering`                   |

## Supplementary Figure 11 - Transcriptomic clusters, individual and batch

See \[`07_rna/`\] for upstream clustering code.

``` r
library(patchwork)
library(systemfonts)

BATCH_VAR <- "run"

## make sure patient_id and batch are on the object
cell_obj$patient_id <- metadata[colnames(cell_obj), "patient_id"]
cell_obj[[BATCH_VAR]] <- metadata[colnames(cell_obj), BATCH_VAR]

cluster_cols <- c("0"="#E41A1C","1"="#377EB8","2"="#4DAF4A","3"="#984EA3",
                  "4"="#FF7F00","5"="#A65628","6"="#F781BF","7"="#00CED1","8"="#666666")

scale_fill_patient <- c("PD48838"="orange","PD52556"="seagreen","PD52561"="slateblue1","PD52565"="#E57E7EFF",
  "PD52568"="green4","PD52570"="plum","PD53751"="pink","PD53752"="#FFD8B2FF","PD53754"="sienna1",
  "PD53755"="violetred","PD53756"="#0F6B99FF","PD53757"="gold","PD53758"="#51A3CCFF","PD53760"="grey87",
  "PD53761"="red4","PD55136"="#6551CCFF","PD55138"="slategrey","PD55139"="#7EC3E5FF","PD55140"="#C3E57EFF",
  "PD57058"="navy")

pd_to_paper <- c(PD48838="IT index", PD52561="IT07", PD52568="IT03", PD52570="MT02",
  PD53751="IT01", PD53752="IT02", PD53754="IT12", PD53755="IT04", PD53756="IT05",
  PD53757="IT08", PD53758="IT09", PD53760="IT10", PD53761="IT06", PD55133="MT07", PD55136="MT06",
  PD55138="MT03", PD55139="MT01", PD55140="MT04", PD55141="MT05", PD55239="IT11", PD57058="IT13")
pid <- as.character(cell_obj$patient_id)
cell_obj$paper_id <- factor(ifelse(pid %in% names(pd_to_paper), pd_to_paper[pid], "YST"),
                            levels = c(sort(unique(pd_to_paper)), "YST"))

## palette re-keyed to paper ids (colours carried from scale_fill_patient), outgroup grey
paper_cols <- setNames(scale_fill_patient[names(pd_to_paper)], pd_to_paper)
paper_cols["YST"] <- "grey22"

## shared theme
umap_theme <- theme(legend.text = element_text(size = 13), legend.title = element_blank(),
                    legend.key.size = unit(6, "mm"),
                    axis.title = element_text(size = 16), axis.text = element_text(size = 13))

u_cluster <- DimPlot(cell_obj, reduction = "umap", group.by = "RNA_snn_res.2.3",
                     pt.size = 3, label = FALSE) +
  scale_colour_manual(values = cluster_cols) +
  labs(title = "cluster", x = "UMAP 1", y = "UMAP 2") + umap_theme
u_patient <- DimPlot(cell_obj, reduction = "umap", group.by = "paper_id",
                     pt.size = 3, label = FALSE) +
  scale_colour_manual(values = paper_cols, na.value = "grey80") +
  labs(title = "patient", x = "UMAP 1", y = "UMAP 2") + umap_theme
u_batch <- DimPlot(cell_obj, reduction = "umap", group.by = BATCH_VAR,
                   pt.size = 3, label = FALSE) +
  labs(title = "batch", x = "UMAP 1", y = "UMAP 2") + umap_theme

## three in one row
row <- u_cluster + u_patient + u_batch + plot_layout(nrow = 1)
svglite(paste0(supp_dir, "umap_cluster_patient_batch.svg"), width = 22, height = 7)
print(row)
dev.off()
```

## Supplementary Figure 12 - Lineage marker expression

See \[`07_rna/`\] for upstream clustering and marker analysis code.

``` r
library(patchwork)
library(systemfonts)
FONT <-"Arial"

markers <- tibble::tibble(
  gene    = c("COL2A1","KRT19","KRT75","MYH11","MAP2","COL1A2","MSX2","AFP"),
  lineage = c("cartilage","epithelium","pilosebaceous unit","muscle",
              "neural","stroma","tooth","YST"),
  colour  = c("pink","#7cd999","#a37955","#EF5C5C","navy","orange","#C154C1","black"))

## expression from the SAME matrix as before
present <- intersect(markers$gene, rownames(edger.df))
missing <- setdiff(markers$gene, rownames(edger.df))
if (length(missing)) message("Markers not in edger.df: ", paste(missing, collapse = ", "))
expr_add <- t(edger.df[present, colnames(cell_obj), drop = FALSE])
colnames(expr_add) <- paste0("expr_", colnames(expr_add))
cell_obj <- AddMetaData(cell_obj, as.data.frame(expr_add))

LOW_CUT  <- 3
HIGH_CAP <- 12
feat_theme <- theme(text        = element_text(family = FONT),
                    axis.title  = element_text(family = FONT, size = 14),
                    axis.text   = element_text(family = FONT, size = 11),
                    plot.title  = element_text(family = FONT, size = 14, face = "bold"),
                    legend.text = element_text(family = FONT, size = 9))
plots <- lapply(seq_len(nrow(markers)), function(i) {
  g <- markers$gene[i]; key <- paste0("expr_", g)
  if (!key %in% colnames(cell_obj[[]])) return(NULL)
  FeaturePlot(cell_obj, features = key, reduction = "umap", pt.size = 2.5,
              order = TRUE) +
    scale_colour_gradientn(
      colours = c("grey88", "grey88", "#c6dbef", "#9ecae1", "#6baed6",
                  "#2171b5", "#08306b", "#06214d"),
      values  = scales::rescale(c(0, LOW_CUT, 5, 6.5, 8, 9, 10.5, HIGH_CAP)),
      limits  = c(0, HIGH_CAP), oob = scales::squish, name = "logCPM") +
    labs(title = paste0(markers$lineage[i], ": ", g), x = "UMAP 1", y = "UMAP 2") +
    theme(plot.title = element_text(family = FONT, colour = markers$colour[i],
                                    size = 14, face = "bold")) +
    feat_theme
})
plots <- plots[!sapply(plots, is.null)]

grid <- wrap_plots(plots, ncol = 3) & theme(text = element_text(family = FONT),
                                            legend.position = "right")
svglite("featureplots_markers.svg", width = 15, height = 12)
print(grid)
dev.off()
```

## Supplementary Figure 13 - Methylation of imprinted loci

Methylation values from `wgbstools vis` (see
[`08_methylation/imprinting_methylation.Rmd`](../../08_methylation/imprinting_methylation.Rmd)).

``` r
library(dplyr)
library(tidyr)
library(tibble)
library(ComplexHeatmap)
library(grid)

ff <- "Arial"   

# inputs
# in.file: methylation_master_summary_new.txt 
# meta.file: ST2 metadata
outdir <- "./"  

dictionary <- c("PD48838h_WGMS"="IT_index_B07","PD52561a_WGMS"="IT07_B01","PD52568a_WGMS"="IT03_B01",
  "PD53751a_WGMS"="IT01_B01","PD53752a_WGMS"="IT02_B01","PD53754a_WGMS"="IT12_B01","PD53755a_WGMS"="IT04_B01",
  "PD53757a_WGMS"="IT08_B01","PD53758a_WGMS"="IT09_B01","PD53760a_WGMS"="IT10_B01","PD53761a_WGMS"="IT06_B01",
  "PD55136a_WGMS"="MT06_B01","PD55138a_WGMS"="MT03_B01","PD55139a_WGMS"="MT01_B01","PD55140a_WGMS"="MT04_B01",
  "PD55239a_WGMS"="IT11_B01","PD55239c_WGMS"="IT11_B02")
samples_qc_pass <- names(dictionary)  

# palettes (from the original heatmap)
met_cols            <- c("<35%"="white","35-65%"="lightblue",">65%"="navy")
scale_fill_site     <- c("gonadal"="seagreen","non-gonadal"="#E57E7EFF")
biopsy_group_colors <- c("Primary"="#b27ebf","Relapse"="#fdb462","2nd relapse"="#A6D854")
origin_colors       <- c("Maternal (M)"="grey18","Paternal (P)"="grey")   # germline methylation origin

# GERMLINE-only DMRs, Secondary/somatic DMRs dropped: IGF2:Ex9, MEG3:TSS, MEG8:Int2, MAGEL2:TSS, NDN:TSS, SNRPN:alt-TSS, SNRPN:Int1-DMR1, SNRPN:Int1-DMR2, ZNF597:TSS, GNAS-NESP:TSS, GNAS A/B:TSS. NB: ZDBF2/GPR1:IG-DMR and MKRN3:TSS-DMR are "gDMR-secondary" hybrids (germline-derived but carry a secondary component) - kept here.

secondary_drop <- c("IGF2_Ex9-DMR","MEG3_TSS-DMR","MEG8_Int2-DMR","MAGEL2_TSS-DMR","NDN_TSS-DMR",
  "SNRPN_alt-TSS-DMR","SNRPN_Int1-DMR1","SNRPN_Int1-DMR2","ZNF597_TSS-DMR","GNAS-NESP_TSS-DMR","GNAS-A_B_TSS-DMR")
row_order <- c(
  "H19_IGF2_IG-DMR","IGF2_alt-TSS-DMR",                                         # 11p15.5 IGF2/H19 (Sperm gDMR)
  "KCNQ1OT1_TSS-DMR",                                                            # 11p15.5 KvDMR (Oocyte gDMR)
  "MEG3_DLK1_IG-DMR",                                                            # 14q32 DLK1/MEG3 (Sperm gDMR)
  "SNURF_TSS-DMR","MKRN3_TSS-DMR",                                               # 15q11-13 PWS/AS (SNURF gDMR; MKRN3 hybrid)
  "GNAS-AS1_TSS-DMR","GNAS-XL_Ex1-DMR",                                          # 20q13 GNAS (Oocyte gDMR)
  "PLAGL1_alt-TSS-DMR","GRB10_alt-TSS-DMR","MEST_alt-TSS-DMR","PEG3_TSS-DMR",
  "PEG10_TSS-DMR","NNAT_TSS-DMR","DIRAS3_Ex2-DMR","DIRAS3_TSS-DMR",              # other classical oocyte gDMRs
  # recently characterised below
  "GPR1-AS_TSS-DMR","ZDBF2_GPR1_IG-DMR","ZNF597_3prime-DMR","INPP5F_Int2-DMR","NAP1L5_TSS-DMR",
  "FAM50B_TSS-DMR","MCTS2P_TSS-DMR","PEG13_TSS-DMR","WRB_alt-TSS-DMR",
  "ZNF331_alt-TSS-DMR1","ZNF331_alt-TSS-DMR2","VTRNA2-1_DMR","SVOPL_alt-TSS-DMR","WDR27_Int13-DMR",
  "ERLIN2_Int6-DMR","FANCC_Int1-DMR","HTR5A_TSS-DMR","IGF1R_Int2-DMR","IGF2R_Int2-DMR",
  "L3MBTL1_alt-TSS-DMR","PPIEL_Ex1-DMR","RB1_Int2-DMR","SNU13_alt-TSS-DMR")

# germline methylation origin
germline_origin <- setNames(rep("Maternal (M)", length(row_order)), row_order)
germline_origin[c("H19_IGF2_IG-DMR","IGF2_alt-TSS-DMR","MEG3_DLK1_IG-DMR","ZDBF2_GPR1_IG-DMR")] <- "Paternal (P)"

# methylation matrix 
met <- read.table(in.file, header = TRUE, sep = "\t")
colnames(met) <- c("sample_id","met_avg","region")
if (max(met$met_avg, na.rm = TRUE) <= 1) met$met_avg <- met$met_avg * 100
mat <- met %>% select(sample_id, region, met_avg) %>%
  pivot_wider(names_from = sample_id, values_from = met_avg) %>%
  column_to_rownames("region") %>% as.matrix()
mode(mat) <- "numeric"
mat <- mat[intersect(row_order, rownames(mat)), intersect(samples_qc_pass, colnames(mat)), drop = FALSE]
miss_row <- setdiff(row_order, rownames(mat)); miss_col <- setdiff(samples_qc_pass, colnames(mat))
if (length(miss_row)) message("row_order not in data: ", paste(miss_row, collapse = ", "))
if (length(miss_col)) message("QC samples not in data: ", paste(miss_col, collapse = ", "))

# per-biopsy site + biopsy group, then block for column split
meta_biopsy <- read.csv(meta.file) %>% group_by(biopsy_id) %>%
  summarise(site_of_primary = dplyr::first(site_of_primary),
            tumour_sample   = dplyr::first(tumour_sample), .groups = "drop")

col_df <- tibble(sample_id = colnames(mat)) %>%
  mutate(biopsy_id = gsub("_WGMS.*", "", sample_id)) %>%
  left_join(meta_biopsy, by = "biopsy_id") %>%
  mutate(
    label = gsub("_", " ", dictionary[sample_id]),                       # dictionary name, no underscores
    site  = factor(site_of_primary, levels = c("non-gonadal","gonadal")),
    tumour_sample = factor(tumour_sample, levels = c("Primary","Relapse","2nd relapse")),
    relapse = tumour_sample %in% c("Relapse","2nd relapse"),
    block = factor(dplyr::case_when(
      !relapse & site == "non-gonadal" ~ "Primary non-gonadal",
      !relapse & site == "gonadal"     ~ "Primary gonadal",
      relapse  & site == "non-gonadal" ~ "Relapse non-gonadal",
      relapse  & site == "gonadal"     ~ "Relapse gonadal"),
      levels = c("Primary non-gonadal","Primary gonadal","Relapse non-gonadal","Relapse gonadal"))) %>%
  arrange(block, sample_id)
if (any(is.na(col_df$block))) message("No metadata/site match: ",
  paste(col_df$sample_id[is.na(col_df$block)], collapse = ", "))
col_df$block <- droplevels(col_df$block)   # drops empty "Relapse non-gonadal" in this QC set

# cluster columns within each block (correlation distance; NA-tolerant; block order kept)
col_df <- col_df %>% group_by(block) %>% group_modify(~{
    s <- .x$sample_id
    if (length(s) > 2) {
      d <- tryCatch(as.dist(1 - cor(mat[, s], use = "pairwise.complete.obs")), error = function(e) NULL)
      if (!is.null(d) && all(is.finite(as.numeric(d)))) s <- s[hclust(d, method = "ward.D2")$order]
    }
    .x[match(s, .x$sample_id), ]
  }) %>% ungroup()
mat <- mat[, col_df$sample_id]

# discretise + annotations
cat_mat <- ifelse(is.na(mat), NA, ifelse(mat < 35, "<35%", ifelse(mat <= 65, "35-65%", ">65%")))
top_ha <- HeatmapAnnotation(
  Site = col_df$site_of_primary, Tumour = as.character(col_df$tumour_sample),
  col = list(Site = scale_fill_site, Tumour = biopsy_group_colors),
  annotation_name_side = "left", na_col = "grey95",
  annotation_name_gp = gpar(fontfamily = ff, fontsize = 8),
  annotation_legend_param = list(title_gp = gpar(fontfamily = ff, fontsize = 9),
                                 labels_gp = gpar(fontfamily = ff, fontsize = 8)))
left_ha <- rowAnnotation(
  Origin = germline_origin[rownames(cat_mat)], col = list(Origin = origin_colors),
  annotation_name_gp = gpar(fontfamily = ff, fontsize = 8),
  annotation_legend_param = list(title = "gDMR origin", title_gp = gpar(fontfamily = ff, fontsize = 9),
                                 labels_gp = gpar(fontfamily = ff, fontsize = 8)))

ht <- Heatmap(cat_mat, name = "Methylation",
  col = met_cols, na_col = "grey90",
  cluster_rows = FALSE, cluster_columns = FALSE,
  column_split = col_df$block, column_title_gp = gpar(fontfamily = ff, fontsize = 9),
  top_annotation = top_ha, left_annotation = left_ha, rect_gp = gpar(col = "grey70"),
  row_names_side = "left", row_names_gp = gpar(fontfamily = ff, fontsize = 7, fontface = "italic"),
  row_labels = gsub("_", " ", rownames(cat_mat)),                        # genes italic, no underscores
  column_labels = col_df$label, column_names_gp = gpar(fontfamily = ff, fontsize = 7),
  heatmap_legend_param = list(title_gp = gpar(fontfamily = ff, fontsize = 9),
                              labels_gp = gpar(fontfamily = ff, fontsize = 8)),
  cell_fun = function(j, i, x, y, w, h, fill) {
    v <- mat[i, j]
    if (!is.na(v)) grid.text(round(v, 1), x, y,
      gp = gpar(fontfamily = ff, fontsize = 5, col = if (v > 65) "white" else "black"))
  })

draw(ht, merge_legend = TRUE)

svglite::svglite(file.path(outdir, "heatmap_imprinting_germline.svg"), width = 8.2, height = 9)  
draw(ht, merge_legend = TRUE) 
dev.off()
```

## Supplementary Figure 14 - Differential expression, gonadal vs non-gonadal

DGE results from Comparison 2 in \[`07_rna/`\].

``` r
library(ggrepel)
library(ggplot2)
library(dplyr)
library(tidyr)
library(svglite)
library(systemfonts)

FONT <- "Arial"

## Volcano: gonadal vs non-gonadal (all primary samples, adjusted for histology and patient)
logfc_threshold <- 2
pval_threshold  <- 0.05

dge_results <- read.csv("DREAM_results.csv", row.names = 1)
dge_results <- dge_results %>% mutate(gene = rownames(dge_results)) %>% dplyr::rename(logfc = logFC, padj = adj.P.Val)  

dge_results$category <- "Not significant"
dge_results$category[dge_results$logfc >=  logfc_threshold & dge_results$padj < pval_threshold] <- "Up in gonadal"
dge_results$category[dge_results$logfc <= -logfc_threshold & dge_results$padj < pval_threshold] <- "Up in non-gonadal"
color_map <- c("Up in gonadal" = "seagreen", "Up in non-gonadal" = "#E57E7EFF", "Not significant" = "gray")

highlight_subset <- dge_results %>% filter(category != "Not significant")  # label all significant genes
message("Significant genes labelled: ", nrow(highlight_subset))

p <- ggplot(dge_results, aes(x = logfc, y = -log10(padj), color = category)) +
  geom_point(alpha = 0.5, size = 4) +
  scale_color_manual(values = color_map) +
  geom_vline(xintercept = c(-logfc_threshold, logfc_threshold), linetype = "dashed") +
  geom_hline(yintercept = -log10(pval_threshold), linetype = "dashed") +
  geom_point(data = highlight_subset, color = "black", size = 5) +
  geom_text_repel(data = highlight_subset, aes(label = gene),
                  family = FONT, size = 5.5, fontface = "bold.italic", color = "black",
                  bg.color = "white", bg.r = 0.15,
                  nudge_x = ifelse(highlight_subset$logfc < 0, -1.5, 1.5),
                  max.overlaps = Inf, box.padding = 0.5, point.padding = 0.3, force = 3,
                  segment.color = "grey50", segment.size = 0.3,
                  min.segment.length = 0, seed = 1) +
  scale_x_continuous(expand = expansion(mult = 0.12)) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.12))) +
  coord_cartesian(clip = "off") +
  labs(x = "Log2 fold change (gonadal vs non-gonadal)",
       y = "-Log10 adjusted P-value", color = "Gene category") +
  theme_minimal(base_family = FONT) +
  theme(text          = element_text(family = FONT),
        legend.position = "right",
        plot.margin   = margin(15, 15, 15, 15),
        axis.title    = element_text(family = FONT, size = 18),
        axis.text     = element_text(family = FONT, size = 20),
        legend.text   = element_text(family = FONT, size = 15),
        legend.title  = element_text(family = FONT, size = 17))

outfile <- "supp_volcano_site_gonadal_vs_nongonadal.svg"
svglite(outfile, width = 12, height = 10, fix_text_size = FALSE)
print(p)
dev.off()
file.exists(outfile)
```

## Supplementary Figure 15 - Expression of imprinted genes

``` r
# Imprinted-EXPRESSION boxplots, gonadal vs non-gonadal
# Gene label coloured by expressed allele: maternal=wine, paternal=navy, unclassified=grey.
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(ggtext)
library(svglite)
library(edgeR)

# Input to be loaded
# qc.df.flt: RNA metadata ST5
# counts.df: RNA raw counts matrix
out.dir  <- "./"

subset.df <- counts.df[, colnames(counts.df) %in% qc.df.flt$sample_id]
rownames(qc.df.flt) <- qc.df.flt$sample_id
metadata  <- qc.df.flt[colnames(subset.df), ]
stopifnot(all(rownames(metadata) == colnames(subset.df)))
dge.mtx.full <- as.matrix(subset.df); storage.mode(dge.mtx.full) <- "integer"
edger.full   <- cpm(calcNormFactors(DGEList(counts = dge.mtx.full), method = "TMM"), log = TRUE, prior.count = 4)

# DMR domain -> ALL genes, expressed allele (geneimprint-verified). 
dmr_genes <- list(
  "H19_IGF2_IG-DMR"    = c(H19="maternal", IGF2="paternal"),
  "IGF2_alt-TSS-DMR"   = c(IGF2="paternal"),
  "KCNQ1OT1_TSS-DMR"   = c(KCNQ1OT1="paternal", CDKN1C="maternal", KCNQ1="maternal", PHLDA2="maternal", SLC22A18="maternal"),
  "MEG3_DLK1_IG-DMR"   = c(MEG3="maternal", DLK1="paternal", MEG8="maternal", RTL1="paternal"),
  "SNURF_TSS-DMR"      = c(SNRPN="paternal", NDN="paternal", MAGEL2="paternal", MKRN3="paternal", NPAP1="paternal"),
  "MKRN3_TSS-DMR"      = c(MKRN3="paternal"),
  "GNAS-AS1_TSS-DMR"   = c(`GNAS-AS1`="paternal", GNAS="unclassified"),
  "GNAS-XL_Ex1-DMR"    = c(GNASXL="paternal"),
  "PLAGL1_alt-TSS-DMR" = c(PLAGL1="paternal", HYMAI="paternal"),
  "GRB10_alt-TSS-DMR"  = c(GRB10="unclassified"),
  "MEST_alt-TSS-DMR"   = c(MEST="paternal", KLF14="maternal"),
  "PEG3_TSS-DMR"       = c(PEG3="paternal", ZIM2="paternal"),
  "PEG10_TSS-DMR"      = c(PEG10="paternal", SGCE="paternal"),
  "NNAT_TSS-DMR"       = c(NNAT="paternal"),
  "DIRAS3_Ex2-DMR"     = c(DIRAS3="paternal"),
  "DIRAS3_TSS-DMR"     = c(DIRAS3="paternal"),
  "GPR1-AS_TSS-DMR"    = c(ZDBF2="paternal"),
  "ZDBF2_GPR1_IG-DMR"  = c(ZDBF2="paternal", GPR1="paternal"),
  "ZNF597_3prime-DMR"  = c(ZNF597="unclassified"),
  "INPP5F_Int2-DMR"    = c(INPP5F="paternal"),
  "NAP1L5_TSS-DMR"     = c(NAP1L5="paternal"),
  "FAM50B_TSS-DMR"     = c(FAM50B="paternal"),
  "MCTS2P_TSS-DMR"     = c(MCTS2="paternal"),
  "PEG13_TSS-DMR"      = c(PEG13="paternal", KCNK9="maternal"),
  "WRB_alt-TSS-DMR"    = c(WRB="unclassified"),
  "ZNF331_alt-TSS-DMR1"= c(ZNF331="paternal"),
  "ZNF331_alt-TSS-DMR2"= c(ZNF331="paternal"),
  "VTRNA2-1_DMR"       = c(`VTRNA2-1`="unclassified"),
  "SVOPL_alt-TSS-DMR"  = c(SVOPL="unclassified"),
  "WDR27_Int13-DMR"    = c(WDR27="unclassified"),
  "ERLIN2_Int6-DMR"    = c(ERLIN2="unclassified"),
  "FANCC_Int1-DMR"     = c(FANCC="unclassified"),
  "HTR5A_TSS-DMR"      = c(HTR5A="unclassified"),
  "IGF1R_Int2-DMR"     = c(IGF1R="unclassified"),
  "IGF2R_Int2-DMR"     = c(IGF2R="unclassified"),
  "L3MBTL1_alt-TSS-DMR"= c(L3MBTL1="paternal"),
  "PPIEL_Ex1-DMR"      = c(PPIEL="unclassified"),
  "RB1_Int2-DMR"       = c(RB1="unclassified"),
  "SNU13_alt-TSS-DMR"  = c(SNU13="unclassified"))

genes_ord <- character(0); expr_class <- c()      # heatmap order
for (v in dmr_genes) for (g in names(v)) if (!(g %in% genes_ord)) { genes_ord <- c(genes_ord, g); expr_class[g] <- v[[g]] }

# rescue symbol mismatches 
aliases <- list(MCTS2 = c("MCTS2P"), PEG13 = c("TRAPPC9"), GNASXL = character(0), HYMAI = character(0))
resolve <- function(g){ if (g %in% rownames(edger.full)) return(g)
  for (a in aliases[[g]]) if (length(a) && a %in% rownames(edger.full)) return(a); NA_character_ }
resolved  <- setNames(vapply(genes_ord, resolve, character(1)), genes_ord)
genes_use <- genes_ord[!is.na(resolved[genes_ord])]                 # keep heatmap order; keep ALL classes
cat("Dropped (not in RNA matrix):", paste(genes_ord[is.na(resolved[genes_ord])], collapse = ", "), "\n")
cat("Plotting", length(genes_use), "genes (of", length(genes_ord), "named by the DMRs)\n")

# Per-patient MEAN (edgeR logCPM), primary RNA, QC-methylation patients 
samples_qc_pass <- c("PD48838h_WGMS","PD52561a_WGMS","PD52568a_WGMS","PD53751a_WGMS","PD53752a_WGMS", "PD53754a_WGMS","PD53755a_WGMS","PD53757a_WGMS","PD53758a_WGMS","PD53760a_WGMS","PD53761a_WGMS", "PD55136a_WGMS","PD55138a_WGMS","PD55139a_WGMS","PD55140a_WGMS","PD55239a_WGMS","PD55239c_WGMS")
met_patients <- unique(substr(gsub("_WGMS", "", samples_qc_pass), 1, 7))
plot_syms <- resolved[genes_use]
primary_samples <- rownames(metadata)[metadata$tumour_sample == "Primary"]
ep <- edger.full[plot_syms, colnames(edger.full) %in% primary_samples, drop = FALSE]
pv <- substr(colnames(ep), 1, 7); ep <- ep[, pv %in% met_patients, drop = FALSE]; pv <- pv[pv %in% met_patients]
means <- sapply(unique(pv), function(p) rowMeans(ep[, pv == p, drop = FALSE])); rownames(means) <- names(plot_syms)
display <- setNames(genes_use, genes_use); display["PEG13"] <- "TRAPPC9"   # measured symbol on axis

site_by_patient <- metadata %>% mutate(patient = substr(sample_id, 1, 7)) %>%
  group_by(patient) %>% summarise(site = dplyr::first(site_of_primary), .groups = "drop") %>%
  filter(patient %in% colnames(means))
cat("Patients:", ncol(means), "| gonadal:", sum(site_by_patient$site=="gonadal"),
    "| non-gonadal:", sum(site_by_patient$site=="non-gonadal"), "\n")

long_all <- as.data.frame(t(means)) %>% mutate(patient = rownames(.)) %>%
  left_join(site_by_patient, by = "patient") %>%
  pivot_longer(any_of(genes_use), names_to = "gene", values_to = "logCPM") %>%
  mutate(imprint = unname(expr_class[gene]),
         gene = factor(gene, levels = genes_use),
         site = factor(site, levels = c("non-gonadal","gonadal")))

# stats: per-gene two-sided Wilcoxon + BH. Direction tested only for classified genes
stat_all <- long_all %>% group_by(gene) %>%
  summarise(imprint = dplyr::first(imprint),
    median_ng = median(logCPM[site=="non-gonadal"]), median_g = median(logCPM[site=="gonadal"]),
    p_value = tryCatch(wilcox.test(logCPM ~ site, exact = FALSE)$p.value, error=function(e) NA_real_), .groups="drop") %>%
  mutate(higher_in = ifelse(median_ng > median_g,"non-gonadal","gonadal"),
         expected = dplyr::case_when(imprint=="paternal"~"non-gonadal", imprint=="maternal"~"gonadal", TRUE~NA_character_),
         fits_profile = ifelse(is.na(expected), NA, higher_in==expected),
         p_adj = p.adjust(p_value, method="BH"),
         stars = cut(p_adj, c(-Inf,0.001,0.01,0.05,Inf), labels=c("***","**","*","ns")))
stat_all$gene <- factor(stat_all$gene, levels = genes_use)
print(as.data.frame(stat_all[order(stat_all$gene), ]), digits = 3)
write.csv(stat_all, file.path(out.dir, "imprint_expression_stats.csv"), row.names = FALSE)

# ONE plot, heatmap order, gene label coloured by class
strip_cols <- c(maternal="#722F37", paternal="#000080", unclassified="grey35")   # wine / navy / grey
lab_map <- setNames(sprintf("<span style='color:%s'>%s</span>", strip_cols[expr_class[genes_use]], display[genes_use]), genes_use)
yr  <- long_all %>% group_by(gene) %>% summarise(ymax=max(logCPM), rng=diff(range(logCPM)), .groups="drop") %>% mutate(rng=ifelse(rng==0,1,rng))
sg  <- stat_all %>% filter(p_adj < 0.05) %>% left_join(yr, by="gene") %>%
  mutate(gene=factor(as.character(gene), levels=genes_use), y.bar=ymax+0.10*rng, y.tick=y.bar-0.03*rng, y.text=y.bar+0.02*rng)

ncol <- 6                                             
p <- ggplot(long_all, aes(site, logCPM)) +
  geom_boxplot(aes(fill = site), outlier.shape = NA, alpha = 0.6, linewidth = 0.3) +
  geom_jitter(position = position_jitter(width = 0.15, seed = 1), size = 0.9, alpha = 0.8) +
  facet_wrap(~gene, scales = "free_y", ncol = ncol, labeller = as_labeller(lab_map)) +
  scale_fill_manual(values = c("gonadal"="seagreen","non-gonadal"="#E57E7EFF")) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.22))) +
  (if (nrow(sg) > 0) list(
    geom_segment(data=sg, aes(x=1,xend=2,y=y.bar,yend=y.bar), inherit.aes=FALSE, linewidth=0.3),
    geom_segment(data=sg, aes(x=1,xend=1,y=y.bar,yend=y.tick), inherit.aes=FALSE, linewidth=0.3),
    geom_segment(data=sg, aes(x=2,xend=2,y=y.bar,yend=y.tick), inherit.aes=FALSE, linewidth=0.3),
    geom_text(data=sg, aes(x=1.5,y=y.text,label=stars), inherit.aes=FALSE, size=3.5, vjust=0))) +
  theme_bw(base_size = 9) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
        strip.text = element_markdown(face = "italic", size = 8), legend.position = "none") +
  labs(x = NULL, y = "logCPM (mean per patient)")
print(p)

# one A4 portrait
ggsave(file.path(out.dir, "imprint_expression_all.svg"), p, width = 8.27, height = 11.69, units = "in", device = svglite::svglite)
```
