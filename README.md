# Teratoma tumour evolution

Code for analysing laser-capture microbiopsy whole-genome, whole-transcriptome and EM-seq methylation data from 'Developmental patterning is an alternative axis of tumour evolution in genomically stable teratoma'.

This repository contains **code only**. No sequencing data, derived individual-level data or clinical data are stored here.

## Analysis

Each Rmd documents its analysis steps and references the corresponding section of the manuscript Methods, where upstream processing and tool versions are described.

| Folder | Content |
|---|---|
| `01_variant_filtering/` | LCM-specific SNV/indel filtering |
| `02_copy_number_cnLOH/` | cnLOH quantification and meiotic error classification |
| `03_signatures/` | De novo extraction (SigProfilerExtractor, HDP), consensus and assignment |
| `04_phylogenetics/` | Phylogeny reconstruction with [Sequoia](https://github.com/TimCoorens/Sequoia) |
| `05_spatial_variance/` | Spatial vs histological variance partitioning and restricted permutation test |
| `06_tree_shape/` | Size-matched tree-shape metrics and cancer-likeness score |
| `07_rna/` | QC, clustering, differential expression (DREAM), GSEA and fetal atlas stage mapping |
| `08_methylation/` | Imprinted DMR methylation analysis |

## Plotting

Code to generate figures is found in `figures/`:

| Figure | Script |
|---|---|
| Figure 1 | `figures/FILENAME.Rmd` |
| Figure 2 | `figures/FILENAME.Rmd` |
| Figure 3 | `figures/FILENAME.Rmd` |
| Figure 4 | `figures/FILENAME.Rmd` |
| Supplementary Figures | `figures/FILENAME.Rmd` |

Note some figures were edited in Illustrator post R.

## Software environment

Versions of the tools and reference data used for the reported results are listed in [`SOFTWARE_VERSIONS.md`](SOFTWARE_VERSIONS.md). A complete list of all installed packages is given in [`software_versions/SOFTWARE_VERSIONS_DETAILED.md`](software_versions/SOFTWARE_VERSIONS_DETAILED.md), and the versions of all packages loaded by each script are recorded in the `sessionInfo_*.txt` file next to that script. Input files are defined at the top of each script or code chunk (or described in comments where data are loaded beforehand) and must be pointed to locally obtained data.

## Data

### Sequencing data

Sequencing data are available through managed access at the European Genome-Phenome Archive (EGA) under accession numbers EGADXXXXXXXXXXX (whole-genome sequencing), EGADXXXXXXXXXXX (whole-transcriptome sequencing) and EGADXXXXXXXXXXX (EM-seq).

### Controlled access data

Input files for analysis and plotting are derived from individual-level patient data and are therefore not included in this repository. Access is subject to governance oversight via the EGA Data Access Committee (DAC ACCESSION). Non-identifying summary data are provided in the Supplementary Tables of the manuscript.

## Citation

If you use this code, please cite:

AUTHORS. Developmental patterning is an alternative axis of tumour evolution in genomically stable teratoma. JOURNAL (YEAR). DOI

## License

This project is licensed under the MIT License (see `LICENSE`).
