Somatic indel filtering pipeline for teratoma WGS data
================

This document describes the filtering for somatic insertions and
deletions (indels) called by cgpPindel v.3.10.0 using blood WGS as a
matched normal, in the order applied. Code is provided for documentation
and paths must be adapted to the user’s environment. Software versions
provided in git repo and commented throughout the script.

# Step 1: Homopolymer and matched-normal filtering

Only PASS variants from cgpPindel were retained. Indels within
homopolymer runs longer than 8bp in the sample were removed, as these
regions are prone to polymerase slippage. Indels with VAF ≥ 0.2 in the
matched normal, or with higher VAF in the normal than in the tumour,
were also excluded, as previously described (DOI:
10.1038/s41596-020-00437-6).

# Step 2: Patient-level pile-up with MQ 30 and MQ 0

A per-patient pile-up across all samples was generated at base quality
25 and mapping quality 30 and, separately, at mapping quality 0. The MQ
0 pile-up is used downstream to compute the MQ30/MQ0 depth ratio, which
identifies poorly mapping regions.

# Step 3: Coverage and read-ambiguity filtering

Additional filtering removed sites with mean coverage \<10× or \>100×
across samples, as abnormally high coverage often indicates repetitive
or poorly mappable regions prone to artefactual variant calls. Variants
for which the combined number of ambiguous or unassigned reads exceeded
the number of supporting reads were also excluded, as previously
described (DOI: 10.1038/s41596-020-00437-6).

# Step 4: Mapping-quality filtering with mosdepth

Indels were retained only if more than half of the reads covering the
indel had mapping quality ≥ 20. Read depth over each indel was computed
with mosdepth v0.3.11, once using all reads and once using reads with MQ
≥ 20, and the ratio was used for filtering.

1.  Create a BED file covering each indel, per sample:

``` bash
cut -f1 patients.txt | while read DIR; do
  if [ -d "$DIR" ]; then
    cd "$DIR" || continue
    for f in *_coorensfiltered.vcf; do
      if [ -f "$f" ]; then
        awk '! /\#/' "$f" | awk '{if(length($4) > length($5)) print $1"\t"($2-1)"\t"($2+length($4)-1); else print $1"\t"($2-1)"\t"($2+length($5)-1)}' > "$f.bed"
      fi
    done
    cd ..
  fi
done
```

2.  Run mosdepth over these regions for each sample (all reads and MQ ≥
    20)

3.  Keep regions where MQ ≥ 20 depth / total depth \> 0.5:

``` bash
cut -f1 patients.txt | while read DIR; do
  if [ -d "$DIR" ]; then
    cd "$DIR" || continue
    if [ -d "mosdepth" ]; then
      cd mosdepth || continue
      for f in *.raw.regions.bed; do
        if [ -f "$f" ]; then
          sampleID=$(basename "$f" ".raw.regions.bed")
          if [ -f "$sampleID.MQ20.regions.bed" ]; then
            paste "$sampleID.MQ20.regions.bed" "$sampleID.raw.regions.bed" | cut -f 1-4,8 | \
              awk '{$6 = $4 / $5}1' | awk '{if($6 > 0.5){print}}' | sed 's/ /\t/g' | cut -f 1-3 > "$sampleID.mqFiltered.bed"
          else
            echo "Warning: $sampleID.MQ20.regions.bed not found in $DIR/mosdepth"
          fi
        fi
      done
      cd ..
    else
      echo "Warning: mosdepth directory not found in $DIR"
    fi
    cd ..
  fi
done
```

4.  Intersect each sample’s VCF with its passing regions (bedtools
    v2.29.0):

``` bash
cut -f1 patients.txt | while read DIR; do
  if [ -d "$DIR" ]; then
    cd "$DIR" || continue
    for f in *_coorensfiltered.vcf; do
      if [ -f "$f" ]; then
        sampleID=$(basename "$f" "_filtered.vcf")
        if [ -f "mosdepth/$sampleID.mqFiltered.bed" ]; then
          intersectBed -header -u -a "$f" -b "mosdepth/$sampleID.mqFiltered.bed" > "$sampleID.mosedepthfiltered.vcf"
        else
          echo "Warning: mosdepth/$sampleID.mqFiltered.bed not found for $f in $DIR"
        fi
      fi
    done
    cd ..
  fi
done
```

# Step 5: Panel of normals and GIAB high-confidence regions

As for substitutionsm sites present in the 1000 Genomes Mutect2 PON
(PASS sites only) were removed, and only variants within GIAB NISTv4.2.1
HG001 GRCh37 high-confidence regions were kept. Input VCFs were the Step
4 outputs.

# Step 6: Threshold and reference homopolymer filtering

| Filter | Threshold | Comments |
|----|----|----|
| MQ30/MQ0 depth ratio | \> 0.5 | Majority of reads mapped with high confidence |
| Supporting reads (MTR) | ≥ 5 | Variants supported by multiple reads |
| Total depth (DEP) | ≥ 10 | Variants at well-covered sites |
| Strand support (MDR) | = 3 | Supporting reads on both strands |
| Reference homopolymer | indels \< 3 bp removed if within 2 bp of a reference homopolymer \> 8 bp | See below |

This script will perform filtering based on well established thresholds
and output a text file with the sites to keep per patient. The latter
will later be intersected with step 5 output to produce final set of
variant calls. Once we know which variants pass all filters in each
sample, we want to filter on a per patient basis. This means, if variant
a passed the thresholds in sample 1, even if it did not pass all filters
for samples 2 and 3 we still want to keep it since likely real.

On top of standard thresholds, this filtering also removes small indels
occurring within large homopolymer runs in the reference genome. The
Step 1 filter assesses homopolymers in the sample sequence. This misses
small indels in homopolymer regions when a nearby SNV disrupts the run
(so the indel is not recognised as slippage), or when the run is counted
on the shorter side of the variant. We therefore also removed indels \<
3 bp located within, or within 2 bp of, homopolymer runs \> 8 bp in the
GRCh37 reference genome.

Reference homopolymers (≥ 5 bp) were identified from the GRCh37 FASTA,
and the output restricted to chromosomes 1–22, X and Y. The file used
for filtering contains only runs \> 8 bp of A/C/G/T, with columns
chromosome, start, end (1-based, inclusive) and base.

``` bash
awk '/^>/{if (NR==1) {print $0} else if (NR>1) {print "\n"$0}}; !/^>/ {printf toupper($0)}' genome.fa | \
  awk -v len=5 -F '' '/^>/{gsub("^>", "", $0); chr=$0}; !/^>/ {base=$1; start=1; end=1; for (i=2; i<=NF+1; i++) {if (base==$(i)) {end=i} else if (base!=$(i)) {if (end-start>=len-1) {print chr"\t"start"\t"end"\t"base"\t"(end-start)+1}; start=i; end=i; base=$(i)}}}' | \
  awk -F'\t' 'BEGIN{OFS="\t"} {split($1,a," ")} a[1]~/^([0-9]+|X|Y)$/ && $4!="N" && $5>8 {print a[1],$2,$3,$4}' | \
  gzip > homopolymers_GRCh37_gt8bp.txt.gz
```

``` r
library(dplyr)   #v1.2.0
library(tidyr)   #v1.3.2
library(purrr)   #v1.2.1
library(stringr) #v1.6.0

#A vector listing all patients (patients.list) needs to be loaded to run this script.

#Load homopolymer Sites

homo.sites<-read.table('homopolymers_GRCh37_mt26_chromosomes_subset.txt', header=F) %>% dplyr::select(V1, V4, V5, V6, V7)
colnames(homo.sites)<-c("chr","start","end","base","size")
homo.sites<-homo.sites %>% mutate(start_extnd=start -2, end_extnd=end + 2) %>% filter(size>8 & base!="N")

#Load per sample variants after step 5
allsnv.lst<-list() #create variant list for threshold filtering
all.vsremoval.lst<-list() #create variant list for homopolymer filter refined
empty_files <- c() #obtain list of samples with 0 high confidence indels
for (i in (1:(length(patients.list)))){
  vcf_files = list.files(pattern = patients.list[i])
  sample_names = substr(vcf_files,1,15)
  patienti.snv=list()
  patienti.vs=list()
  for (j in 1:length(vcf_files)) {
    lines <- readLines(vcf_files[j])
    lines <- lines[!grepl("^#", lines)]
    if (length(lines) == 0) {
      empty_files <- c(empty_files, sample_names[j])
      next
    }
    temp_raw <- read.table(vcf_files[j], comment.char = "#", header = FALSE)
    temp = temp_raw %>%
      mutate(mut_id_pos = paste(V1, V2, sep = '_'),
             mut_id_var = paste(V1, V2, V4, V5, sep = '_')) %>% dplyr::select(mut_id_var)
    patienti.snv[j]=temp

    temp.vs<- temp_raw %>%
      mutate(mut_id_pos = paste(V1, V2, sep = '_'),
             mut_id_var = paste(V1, V2, V4, V5, sep = '_'),
             indel_size = as.integer(str_extract(V8, "(?<=LEN=)[0-9]+")), #ref - alt, so indels will be negative
             indel_class = str_extract(V8, "(?<=VT=)[^;]+")) %>%
    dplyr::select(V1,V2,V4,V5,mut_id_pos,mut_id_var, indel_size, indel_class)
    colnames(temp.vs)=c('chr','pos','ref','alt','mut_id_pos','mut_id_var', 'indel_size', 'indel_class')
    patienti.vs[[j]]=temp.vs
  }
  #List for threshold filtering
  names(patienti.snv)<-sample_names
  patienti.snv <- patienti.snv[!sapply(patienti.snv, is.null)]
  allsnv.lst[[i]]<-patienti.snv
  names(allsnv.lst)[[i]]<-patients.list[i]
  #List for refined homopolymer filtering
  names(patienti.vs)<-sample_names
  patienti.vs <- patienti.vs[!sapply(patienti.vs, is.null)]
  all.vsremoval.lst[[i]]<-patienti.vs
  names(all.vsremoval.lst)[[i]]<-patients.list[i]

}
print('SNV lists loaded!')

#Load pile-up with MQ30 and BQ25
vafs.mp30<-list()
for (i in (1:(length(patients.list)))){
  cgpvaf_file = list.files(pattern = patients.list[i])
  PD_vaf_mp30=read.table(cgpvaf_file,header=T) %>% mutate(mut_id_pos=paste(Chrom,Pos,sep="_"),mut_id_var=paste(Chrom,Pos, Ref, Alt, sep="_"))
  vafs.mp30[[i]]<-PD_vaf_mp30
  names(vafs.mp30)[[i]]<-patients.list[i]
}

##Load pile-up with MQ0 and BQ25

vafs.mp0<-list()
for (i in (1:(length(patients.list)))){
  cgpvaf_file = list.files(pattern = patients.list[i])
  PD_vaf_mp0=read.table(cgpvaf_file,header=T) %>%  mutate(mut_id_pos=paste(Chrom,Pos,sep="_"),mut_id_var=paste(Chrom,Pos, Ref, Alt, sep="_"))
  vafs.mp0[[i]]<-PD_vaf_mp0
  names(vafs.mp0)[[i]]<-patients.list[i]
}
print('cgpVAfoutputs loaded!')

#Process data for downstream filtering, in particular for  DEP, FW/RV, MQ ratio, SUPP.READS filters
#Extract DEP, FW/RV read support information, and SUPP reads
filtering.dfs<-list()
for (i in (1:(length(patients.list)))){
  vaf.df<-vafs.mp30[patients.list[i]][[1]]
  PD.df=cbind(vaf.df %>% dplyr::select(mut_id_var),vaf.df[,grepl("DEP|MDR|MTR",names(vaf.df))]) %>% dplyr::select(-(2:4))
  filtering.dfs[[i]]<-PD.df
  names(filtering.dfs)[[i]]<-patients.list[i]
}
#Obtain ratio of MQ30/total reads mapped
filt.input.df.lst<-list()
for (i in (1:(length(patients.list)))){
  mq30.df<-vafs.mp30[patients.list[i]][[1]]
  PD.mq30=cbind(mq30.df %>% dplyr::select(mut_id_var),mq30.df[,grepl("DEP",names(mq30.df))]) %>% dplyr::select(-2) %>% arrange(mut_id_var)

  mq0.df<-vafs.mp0[patients.list[i]][[1]]
  PD.mq0=cbind(mq0.df %>% dplyr::select(mut_id_var),mq0.df[,grepl("DEP",names(mq0.df))]) %>% dplyr::select(-2) %>% arrange(mut_id_var)

  ratio.df<-PD.mq30[2:ncol(PD.mq30)]/PD.mq0[2:ncol(PD.mq0)]
  ratio.df<-cbind(mut_id_var=PD.mq30$mut_id_var, ratio.df)
  colnames(ratio.df) = gsub("DEP", "MQRAT", colnames(ratio.df))

  df.tofilter<-inner_join(ratio.df,filtering.dfs[[i]], by=c('mut_id_var'))
  filt.input.df.lst[[i]]<-df.tofilter
  names(filt.input.df.lst)[[i]]<-patients.list[i]
}

print("DF for filtering generated!")

#Filtering thresholds
samples<-unname(unlist(lapply(allsnv.lst, names))) #only take non_empty files
keep.lst<-list()
for (i in (1:(length(patients.list)))){
  pt_x.df<-filt.input.df.lst[patients.list[i]][[1]]
  rownames(pt_x.df)<-pt_x.df$mut_id_var
  pt_samples <- samples[grepl(paste0("^", patients.list[i]), samples)]
  kept.perpat<-list()
  for (j in (1:length(pt_samples))){
    #select first sample to filter
    persample.filt <- pt_x.df[, grepl(pt_samples[j], colnames(pt_x.df))]
    #take only variants that passed previous filters for this sample
    sam.var<-allsnv.lst[[patients.list[i]]][[pt_samples[j]]]
    persample.filt <- persample.filt[rownames(persample.filt) %in% sam.var, ]
    #Filter based on thresholds
    persample.flt<-persample.filt %>% filter(persample.filt[,1]>0.5 & persample.filt[,2]>=5 & persample.filt[,3]>=10 & persample.filt[,4]==3)
    #Extract pass muts x sample
    persample.mut<-rownames(persample.flt)
    kept.perpat[[j]]<-persample.mut
    names(kept.perpat)[[j]]<-pt_samples[j]
  }
  keep.lst[[i]]<-kept.perpat
  names(keep.lst)[[i]]<-patients.list[i]
}

#Filter variants in homopolymers >8
PD.final.kept.lst<-list()
for (i in (1:(length(patients.list)))){
  pt_x.lst<-all.vsremoval.lst[patients.list[i]][[1]]
  samples<-names(pt_x.lst)
  kept.perpat<-list()
  for (j in (1:length(samples))){
    persample.filt<-pt_x.lst[samples[j]][[1]]
    #Subset to variants that passed previous filtering
    prev.pass<-keep.lst[[patients.list[i]]][[samples[j]]]
    persample.filt<-persample.filt %>% filter(mut_id_var %in% prev.pass)
    #Apply homopolymer filter only to small indels
    long.indels.keep<-persample.filt %>% filter(indel_size>2)
    long.indels.keep<-long.indels.keep$mut_id_var
    chr.per.sample<-unique(persample.filt$chr)
    variants_smp_x.keep<-c()
    for (c in 1:length(chr.per.sample)){
      chr.flt<-chr.per.sample[c]
      indels.keep<- persample.filt %>% filter(chr %in% chr.flt)
      homo.chr<- homo.sites %>% filter(chr %in% chr.flt)
      indels.keep<-indels.keep %>% mutate(in_homo_run = map_chr (
        .x = pos,
        .f = ~ if_else(
          condition = any(.x >= homo.chr$start_extnd & .x <= homo.chr$end_extnd),
          true = "YES",
          false = "NO"
        )
      ))
      indels.keep<-indels.keep %>% filter(in_homo_run == 'NO')
      variants_smp_x.keep<-c(variants_smp_x.keep, indels.keep$mut_id_var)
    }
    variants_smp_x.keep<-unique(c(variants_smp_x.keep, long.indels.keep))
    kept.perpat[[j]]<-variants_smp_x.keep
    names(kept.perpat)[[j]]<-names(pt_x.lst[j])
  }
  PD.final.kept.lst[[i]]<-kept.perpat
  names(PD.final.kept.lst)[[i]]<-patients.list[i]
}

#Obtain unique kept per patient to filter pile-up
chr_order <- c(1:22, "X", "Y")

for (i in (1:(length(patients.list)))){
  keep<-PD.final.kept.lst[patients.list[i]][[1]]
  keep<-unique(unlist(keep))
  sample_indel.df<-data.frame()
  for (j in (1:length(keep))){
    indel.x.df<-data.frame(mut_id_var=keep[j])
    indel.x.df<-indel.x.df %>% separate(mut_id_var, into = c("chr", "pos", "ref", "alt"), sep = '_')
    sample_indel.df<-rbind(sample_indel.df, indel.x.df)
  }
  sample_indel.df<-sample_indel.df %>% mutate(chr = factor(chr, levels = chr_order)) %>% arrange(chr, pos)
  write.table(sample_indel.df,file=(paste(patients.list[i], '.txt', sep='')),sep="\t",row.names=FALSE, col.names = F, quote = F)
}
print('Per patient variant summaries created!')

#Filter previously generated pile-ups

for (i in (1:(length(patients.list)))){
  keep<-PD.final.kept.lst[patients.list[i]][[1]]
  keep<-unique(unlist(keep))
  p.up<-vafs.mp30[patients.list[i]][[1]]
  p.up.flt<-p.up %>% filter(mut_id_var %in% keep)
  write.table(p.up.flt, paste0("filtered_pileup/", patients.list[i], ".tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
}

print('Done!')
```
