Somatic substitution filtering pipeline for teratoma WGS data
================

This document describes the filtering for somatic substitutions called
by CaVEMan v1.15.2 using blood WGS as a matched normal, in the order
applied. Code is provided for documentation and paths must be adapted to
the user’s environment. Software versions provided in git repo and
commented throughout the script.

# Step 1: Initial filtering

Samples were filtered by subsetting to PASS,median alignment score (ASRD
≥0.87) and clipping index (CLPM=0) to minimise mapping artefacts. Common
germline polymorphisms annotated in dbSNP v151 (DOI:
10.1093/nar/29.1.308) were also removed, along with variants associated
with cruciform DNA amplification artefacts, as previously described
(DOI: 10.1038/s41596-020-00437-6).

# Step 2: Panel of normals and GIAB high-confidence regions

Sites present in the 1000 Genomes Mutect2 PON (PASS sites only) were
removed, and only variants within GIAB NISTv4.2.1 HG001 GRCh37
high-confidence regions were kept. Files used for outersect/intersect in
folder (pass_Mutect2-WGS-panel-b37.vcf.gz; confident_regions.bed.gz).

# Step 3: Patient level mutation pile-up with BQ 25 and MQ 30.

Note MQ 0 was also run. This was used downstream to be able to perfom
MQ30/MQ0 ratio, allowing the identification of poor mapping quality
regions.

# Step 4: Additional filtering

| Filter | Threshold | Comments |
|----|----|----|
| MQ30/MQ0 depth ratio | \> 0.5 | majority of reads mapped with high confidence |
| Supporting reads (MTR) | ≥ 4 | Variants supported by multiple reads |
| Total depth (DEP) | ≥ 10 | Variants at well covered sites |
| Strand support (MDR) | = 3 | Reads on both strands |

``` r
library(dplyr) #v1.2.0
library(tidyr) #v1.3.2

#A vector listing all patients (patients.list) and a vector listing all samples (samples) needs to be loaded to run this script.

#Load vcf output from step 2 filtering
allsnv.lst<-list()
for (i in (1:(length(patients.list)))){
  vcf_files = list.files(pattern = patients.list[i])
  sample_names = substr(vcf_files,1,15)
  patienti.snv=list()
  for (j in 1:length(vcf_files)) {
    temp=read.table(vcf_files[j],comment.char = "#", header=F) %>%
      mutate(mut_id_pos=paste(V1, V2, sep = '_'), mut_id_var=paste(V1, V2, V4, V5, sep = '_')) %>% dplyr::select(mut_id_var)
    patienti.snv[j]=temp
  }
  names(patienti.snv)<-sample_names
  allsnv.lst[[i]]<-patienti.snv
  names(allsnv.lst)[[i]]<-patients.list[i]
}

print('SNV lists loaded!')

#Load patient mutation pile-up (including mutations with base quality 25 and mapping quality 30)
vafs.mp30<-list()
for (i in (1:(length(patients.list)))){
  cgpvaf_file = list.files(pattern = patients.list[i])
  PD_vaf_mp30=read.table(cgpvaf_file,header=T) %>% mutate(mut_id_pos=paste(Chrom,Pos,sep="_"),mut_id_var=paste(Chrom,Pos, Ref, Alt, sep="_"))
  vafs.mp30[[i]]<-PD_vaf_mp30
  names(vafs.mp30)[[i]]<-patients.list[i]
}

#Load patient mutation pile-up (including mutations with base quality 25 and mapping quality 0)
vafs.mp0<-list()
for (i in (1:(length(patients.list)))){
  cgpvaf_file = list.files(pattern = patients.list[i])
  PD_vaf_mp0=read.table(cgpvaf_file,header=T) %>% mutate(mut_id_pos=paste(Chrom,Pos,sep="_"),mut_id_var=paste(Chrom,Pos, Ref, Alt, sep="_"))
  vafs.mp0[[i]]<-PD_vaf_mp0
  names(vafs.mp0)[[i]]<-patients.list[i]
}
print('cgpVAfoutputs loaded!')

#Generate data frame's for filtering
filtering.dfs<-list()
for (i in (1:(length(patients.list)))){
  vaf.df<-vafs.mp30[patients.list[i]][[1]]
  PD.df=cbind(vaf.df %>% dplyr::select(mut_id_var),vaf.df[,grepl("DEP|MDR|MTR",names(vaf.df))]) %>% dplyr::select(-(2:4))
  filtering.dfs[[i]]<-PD.df
  names(filtering.dfs)[[i]]<-patients.list[i]
}

filt.input.df.lst<-list() #obtain percentage of total reads mapped with high quality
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

#High quality reads > 50% high mapping quality, supporting reads both directions (fw and rv), and supporting reads >=4 + DEP >=10 (high base quality) 
keep.lst<-list()
for (i in (1:(length(patients.list)))){
  pt_x.df<-filt.input.df.lst[patients.list[i]][[1]]
  rownames(pt_x.df)<-pt_x.df$mut_id_var
  pt_samples <- samples[grepl(paste0("^", patients.list[i]), samples)]
  kept.perpat<-list()
  for (j in (1:length(pt_samples))){
    persample.filt <- pt_x.df[, grepl(pt_samples[j], colnames(pt_x.df))] #select first sample to filter
    sam.var<-allsnv.lst[[patients.list[i]]][[pt_samples[j]]] #take only variants into account that passed filtering step 1 for this sample
    persample.filt <- persample.filt[rownames(persample.filt) %in% sam.var, ]
    persample.flt<-persample.filt %>% filter(persample.filt[,1]>0.5 & persample.filt[,2]>=4 & persample.filt[,3]>=10 & persample.filt[,4]==3) #filter based on thresholds
    persample.mut<-rownames(persample.flt)
    kept.perpat[[j]]<-persample.mut
    names(kept.perpat)[[j]]<-pt_samples[j]
  }
  keep.lst[[i]]<-kept.perpat
  names(keep.lst)[[i]]<-patients.list[i]
}
print('All filtering complete!')

#Variants kept per patient
chr_order <- c(1:22, "X", "Y")

for (i in (1:(length(patients.list)))){
  keep<-keep.lst[patients.list[i]][[1]]
  keep<-unique(unlist(keep))
  sample_subs.df<-data.frame()
  for (j in (1:length(keep))){
    sub.x.df<-data.frame(mut_id_var=keep[j])
    sub.x.df<-sub.x.df %>% separate(mut_id_var, into = c("chr", "pos", "ref", "alt"), sep = '_')
    sample_subs.df<-rbind(sample_subs.df, sub.x.df)
  }
  sample_subs.df<-sample_subs.df %>% mutate(chr = factor(chr, levels = chr_order)) %>% arrange(chr, pos)
  write.table(sample_subs.df,file=(paste(patients.list[i], '.txt', sep='')),sep="\t",row.names=FALSE, col.names = F, quote = F)
}
print('Per patient variant summaries created!')

#Filter previously generated pile-up (MQ30) with kept variants
for (i in (1:(length(patients.list)))){
  keep<-keep.lst[patients.list[i]][[1]]
  keep<-unique(unlist(keep))
  p.up<-vafs.mp30[patients.list[i]][[1]]
  p.up.flt<-p.up %>% filter(mut_id_var %in% keep)
  write.table(p.up.flt, paste0("filtered_pileup/", patients.list[i], ".tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
}
print('Done!')
```

Per-patient aggregation of filtered variants:

The read-level filters above were applied independently to each sample.
Because samples from the same patient share part of their somatic
history, a variant that passes all filters in one sample is strong
evidence that it is real in that patient. If the same variant then fails
a filter in another sample of that patient, this most likely reflects
lower coverage or lower VAF in that sample rather than an artefact. We
therefore took, for each patient, the union of variants passing all
read-level filters in any of its samples. For example, if a variant
passes all filters in sample 1 but not in samples 2 and 3, it is
retained in samples 2 and 3 as well (after step 3).

# Step 5: SBS91 artefact removal

Sites in the genome containing the sequence GGTGGTCTC/GAGACCACC were
dropped from final calls in pile-up (fwd_rv_sbs91_8bpcontext_hg19.bed).
