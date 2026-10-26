Phylogeny building for teratoma genomes
================

## 1. Obtain copy number regions

Copy number (CN) changes were largely conserved across microbiopsies
from the same patient. We therefore took samples that passed that passed
QC in the hmf pipeline and collapsed all CN alterations at the patient
level: e.g. if in a patient one sample carries an alteration from 24 to
25 Mb and another from 23 to 24 Mb, the region 23–25 Mb is excluded in
all samples of that patient. For robustness, only segments ≥1 Mb were
considered. To remove spurious calls, CN-altered segments were retained
only if the same chromosome carried a CN alteration in at least two
samples from the same patient (CN alterations were consistent across
samples on manual inspection). Segments from one sample with noisy CN
calls were removed after this filtering step. Sequoia already considers
only the clonal fraction of mutations (–mixmodel=T), so this CN
exclusion is an additional, conservative safeguard.

``` r
library(dplyr)
library(purrr)
library(GenomicRanges)

# Input: lcm.sam = vector of sample IDs
# cn_dir = directory with one EBI CN segment file per sample
cn_dir <- "path/to/cn_files/"

# Create a data frame with the CN-altered segments of all samples
pat.cn<-data.frame()
for (i in (1:(length(lcm.sam)))){
      hmf_file = list.files(path=cn_dir,pattern = lcm.sam[i])
      temp=read.csv(paste(cn_dir,hmf_file, sep=""), header = T, sep = "\t") %>%
          mutate(sample_id=lcm.sam[i], biopsy_id=substr(sample_id, 1,8), patient_id=substr(sample_id,1,7)) %>% dplyr::select(sample_id, biopsy_id, patient_id, chromosome, start, end, copyNumber, segmentStartSupport ,segmentEndSupport, minorAlleleCopyNumber, majorAlleleCopyNumber) %>% mutate(length = end - start) %>%
  filter(length >= 1e6)
      
      #Find regions with copy number alterations. 
      if ("Y" %in% temp$chromosome) { 
        filtered_df <- temp %>% filter((chromosome %in% c("X", "Y") & (copyNumber < 0.5 | copyNumber > 1.5)) | (!chromosome %in% c("X", "Y") & (copyNumber < 1.5 | copyNumber > 2.5)))} else {
    filtered_df <- temp %>% filter(copyNumber < 1.5 | copyNumber > 2.5)}
      
      if (nrow(filtered_df)>0){
      #Collapse adjacent segments
      gr <- GRanges(
      seqnames = filtered_df$chromosome,
      ranges = IRanges(start = filtered_df$start, end = filtered_df$end))

      collapsed_gr <- GenomicRanges::reduce(gr)

      # Convert back to dataframe
        result_df <- data.frame(sample_id=lcm.sam[i], biopsy_id=substr(lcm.sam[i], 1,8), patient_id=substr(lcm.sam[i],1,7), chromosome = as.character(seqnames(collapsed_gr)), start = start(collapsed_gr), end = end(collapsed_gr))}
      
      pat.cn<-rbind(pat.cn, result_df)
}

# Keep CN-altered segments on chromosomes altered in at least 2 samples of the same patient,then remove the sample with noisy CN calls
pat.cn.filt<-pat.cn %>%
  group_by(patient_id, chromosome) %>%
  mutate(n_samples_chr = n_distinct(sample_id)) %>%
  ungroup() %>%
  filter(n_samples_chr > 1) %>% filter(sample_id !="PD48838e_lo0013") #clearly noisy calls (IT_index_B04_C13 in the paper)

#Final collapse per patient
result <- pat.cn.filt %>%
  split(.$patient_id) %>%
  map_dfr(function(patient_df) { #For each patient's data frame, run the next code block.
    
    # Convert to GRanges
    gr <- makeGRangesFromDataFrame(patient_df, keep.extra.columns = TRUE)
    
    # Collapse overlapping/adjacent ranges
    collapsed_gr <- GenomicRanges::reduce(gr)
    
    # Convert back to dataframe and add patient_id
    collapsed_df <- as.data.frame(collapsed_gr) %>%
      mutate(patient_id = unique(patient_df$patient_id)) %>%
      dplyr::select(patient_id, chromosome = seqnames, start, end)
})

write.table(result, file = "segments.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
```

## 2. Filter Sequoia input to exclude CN-altered regions

``` bash
#!/bin/bash
# Input: one SNV table per patient, <patient>_filtered.tsv (column 3 = chromosome, column 4 = position)
# Requires GNU awk.
# Patients without CN-altered segments are skipped here; their *_filtered.tsv files were used directly as Sequoia input.

SEGMENTS_FILE="segments.tsv"

# Process each TSV file
for tsv_file in *_filtered.tsv; do
    # Extract patient ID from filename (format: PD12345_filtered.tsv)
    patient=$(basename "$tsv_file" _filtered.tsv)
    
    echo "Processing $patient ($tsv_file)"
    
    # Check if this patient has segments
    if ! grep -q "^$patient" "$SEGMENTS_FILE"; then
        echo "  No segments found for $patient - keeping all variants"
        continue
    fi
    
    # Create filtered file
    {
        # Keep header
        head -n1 "$tsv_file"
        
        # Filter variants - exclude those within segments
        tail -n+2 "$tsv_file" | awk -F'\t' -v pat="$patient" '
        BEGIN {
            # Read segments for this patient only
            while ((getline line < "'$SEGMENTS_FILE'") > 0) {
                if (NR == 1) continue  # Skip header
                split(line, fields, "\t")
                if (fields[1] == pat) {
                    # Store segments: segments[chrom][i] = "start:end"
                    chrom = fields[2]
                    start = fields[3] + 0  # Force numeric
                    end = fields[4] + 0    # Force numeric
                    segments[chrom][++count[chrom]] = start":"end
                }
            }
            close("'$SEGMENTS_FILE'")
        }
        {
            # Current variant
            chrom = $3
            pos = $4 + 0  # Force numeric
            
            # Only check if this chromosome has segments
            if (chrom in segments) {
                exclude = 0
                for (i = 1; i <= count[chrom]; i++) {
                    split(segments[chrom][i], range, ":")
                    start_pos = range[1] + 0  # Force numeric
                    end_pos = range[2] + 0    # Force numeric
                    if (pos >= start_pos && pos <= end_pos) {
                        exclude = 1
                        break
                    }
                }
                if (!exclude) print $0
            } else {
                # No segments on this chromosome - keep variant
                print $0
            }
        }'
    } > "${patient}_segments_removed.tsv"
    
    echo "  Created ${patient}_segments_removed.tsv"
done

echo "All patients processed!"
```

## 3. Tree building with Sequoia

Key decisions for tree building:

- Only SNVs were used as input.
- Filtering was performed prior to Sequoia, therefore
  `--germline_cutoff=1` and `--snv_rho=0`.
- SNVs were called with CaVEMan against a matched blood normal.
- Coverage and clonality varied between samples, therefore
  `--mixmodel=T`.
- Clustering methods were not used for teratomas given the low number of
  mutations.
- Trees were built on autosomal SNVs only.

Software: R 4.3.1; Sequoia `build_phylogeny.R`; MPBoot v1.1.0.

# Build trees

``` bash
# One HPC job per patient
for file in input/*.tsv; do patient=$(basename $file | cut -c 1-7); Rscript ./build_phylogeny.R --cgpvaf_output $file --output_dir rooted_trees/${patient}/ --germline_cutoff=1 --snv_rho=0 --mpboot_path=path/to/mpboot-1.1.0/bin/ -i ${patient} --keep_ancestral=T --mixmodel=T ; done
```
