Signature analysis
================

## Signature analysis

To avoid double counting of mutations shared between samples, mutational
signatures were extracted from the set of unique mutations per patient.

### Compile unique mutations per patient

``` bash
# patients.txt: one patient ID per line (first column)
# ../vcf_files/: per-sample SNV VCFs, file names starting with the patient ID
cut -f1 patients.txt | while read PAT ; do ls --color=never ../vcf_files/${PAT}*.vcf | while read FILE ; do grep "^#" -v $FILE | cut -f1,2,4,5 ; done | sort -k1,1 -k2,2n | uniq > $PAT.txt ; done
```

### Convert per-patient mutation lists to minimal VCFs

``` bash
for file in PD*.txt; do
if [ -f "$file" ]; then
echo "Processing $file..."
output_file="${file%.txt}.vcf"
{
  echo -e "#Chrom\tPos\tFilt\tRef\tAlt"
  awk 'BEGIN{OFS="\t"} {print $1, $2, ".", $3, $4}' "$file"
} > "$output_file"
fi
done
```

### Signature extraction

Signatures were extracted with two tools and the results compared with
each other and with COSMIC.

#### SigProfilerExtractor

SigProfilerExtractor v1.1.24 with SigProfilerMatrixGenerator v1.2.30
(Python 3.11.6): SBS96 context, 2–15 signatures, COSMIC v3.4.

``` python
from SigProfilerExtractor import sigpro as sig

if __name__ == "__main__":
    sig.sigProfilerExtractor("vcf", "sigOut/", "sigIn/",
                             reference_genome="GRCh37", opportunity_genome="GRCh37",
                             context_type="SBS96", exome=False,
                             minimum_signatures=2, maximum_signatures=15,
                             nmf_replicates=500, resample=True, batch_size=1,
                             cpu=-1, gpu=True, nmf_init="nndsvd_min",
                             precision="single", matrix_normalization="gmm",
                             cosmic_version=3.4)
```

#### HDP

R 4.3.1; hdp v\[X\].

##### Step 1: Prepare HDP input

Convert the SigProfilerMatrixGenerator SBS96 matrix (unique mutations
per patient) into HDP input format and create a patient-to-tumour-group
key.

``` r
library(dplyr)

mutations=read.table("teratoma_xpat.SBS96.all", header = T, row.names = 1) #SigProfilerMatrixGenerator output

metadata=read.csv("final_DNA_metadata.csv", header = T) 
metadata= metadata %>% dplyr::select(patient_id, tumour_group_level1) %>% dplyr::distinct()

#Transform SigProfiler trinucleotide matrix to HDP input
trinuc_mut_mat<-as.data.frame(t(mutations))
trinuc_mut_mat$Sample <- rownames(trinuc_mut_mat)  
trinuc_mut_mat <- trinuc_mut_mat[, c("Sample", colnames(trinuc_mut_mat)[-ncol(trinuc_mut_mat)])]
trinuc_mut_mat<-as.matrix(trinuc_mut_mat)

write.table(trinuc_mut_mat, "trinuc_mut_mat.txt", sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE) 

#Get metadata in the same order as trinuc matrix
trinuc_mut_mat_ordered <- as.data.frame(trinuc_mut_mat)
metadata_ordered <- metadata[match(trinuc_mut_mat_ordered$Sample, metadata$patient_id), ]

all.equal(trinuc_mut_mat_ordered$Sample,metadata_ordered$patient_id) #check if same order

#Create key table
tumour.group.key<-data.frame(Patient=metadata_ordered$patient_id, Tumour_group=metadata_ordered$tumour_group_level1)

write.table(tumour.group.key, "tumour_group_key.txt", sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE) 
```

##### Step 2: Run 20 independent HDP chains

HDP structure: root node → one parent node per tumour group → one data
node per patient. Each chain: 30,000 burn-in iterations, 100 posterior
samples collected every 200 iterations, 3 concentration-parameter
iterations per sample; seeds `n*300` (activation) and `n*1000`
(posterior sampling) for chain `n`.

``` bash
for n in $(seq 1 20); do
  Rscript hdp_single_chain.R $n
done
```

`hdp_single_chain.R`:

``` r
options(stringsAsFactors = F)
library(tidyverse)
library(hdp)
lower_threshold=0
n=as.numeric(commandArgs(T)[1])

mutations=read.table("trinuc_mut_mat.txt", header=T,check.names =F, sep="\t",quote = "", row.names=1)
tinuc_sort <- c("A[C>A]A","A[C>A]C","A[C>A]G","A[C>A]T","C[C>A]A","C[C>A]C","C[C>A]G","C[C>A]T","G[C>A]A","G[C>A]C","G[C>A]G","G[C>A]T","T[C>A]A","T[C>A]C","T[C>A]G","T[C>A]T","A[C>G]A","A[C>G]C","A[C>G]G","A[C>G]T","C[C>G]A","C[C>G]C","C[C>G]G","C[C>G]T","G[C>G]A","G[C>G]C","G[C>G]G","G[C>G]T","T[C>G]A","T[C>G]C","T[C>G]G","T[C>G]T","A[C>T]A","A[C>T]C","A[C>T]G","A[C>T]T","C[C>T]A","C[C>T]C","C[C>T]G","C[C>T]T","G[C>T]A","G[C>T]C","G[C>T]G","G[C>T]T","T[C>T]A","T[C>T]C","T[C>T]G","T[C>T]T","A[T>A]A","A[T>A]C","A[T>A]G","A[T>A]T","C[T>A]A","C[T>A]C","C[T>A]G","C[T>A]T","G[T>A]A","G[T>A]C","G[T>A]G","G[T>A]T","T[T>A]A","T[T>A]C","T[T>A]G","T[T>A]T","A[T>C]A","A[T>C]C","A[T>C]G","A[T>C]T","C[T>C]A","C[T>C]C","C[T>C]G","C[T>C]T","G[T>C]A","G[T>C]C","G[T>C]G","G[T>C]T","T[T>C]A","T[T>C]C","T[T>C]G","T[T>C]T","A[T>G]A","A[T>G]C","A[T>G]G","A[T>G]T","C[T>G]A","C[T>G]C","C[T>G]G","C[T>G]T","G[T>G]A","G[T>G]C","G[T>G]G","G[T>G]T","T[T>G]A","T[T>G]C","T[T>G]G","T[T>G]T")
mutations <- mutations[tinuc_sort]

key_table=read.table("tumour_group_key.txt", header=T, check.names=FALSE, sep="\t",quote = "")
key_table <- key_table %>%
  arrange(Tumour_group, Patient)

mutations <- mutations[key_table$Patient, ]

#No minimum mutation threshold applied (data are at patient level)
# sample_remove=rownames(mutations)[rowSums(mutations)<lower_threshold]
# mutations=mutations[!rownames(mutations)%in%sample_remove,]
# key_table=key_table[!key_table$Sample%in%sample_remove,]
freq=table(key_table$Tumour_group)

#Tumour group as parent node (1 hierarchy level)
hdp_mut <- hdp_init(ppindex = c(0, rep(1,length(freq)),rep(2:(length(freq)+1), times=freq)), # index of parental node
                    cpindex = c(1, rep(2,length(freq)),rep(3:(length(freq)+2), times=freq)), # index of the CP to use
                    hh = rep(1, 96), # prior is uniform over 96 categories
                    alphaa = rep(1,length(freq)+2), # shape hyperparameters for CPs
                    alphab = rep(1,length(freq)+2))  # rate hyperparameters for CPs

hdp_mut <- hdp_setdata(hdp_mut, 
                       dpindex = (length(freq)+2):numdp(hdp_mut), # index of nodes to add data to
                       mutations)

hdp_activated <- dp_activate(hdp_mut, 1:numdp(hdp_mut), initcc=10,seed=n*300)

chain=hdp_posterior(hdp_activated,
                    burnin=30000,
                    n=100,
                    seed=n*1000,
                    space=200,
                    cpiter=3)
saveRDS(chain,paste0("hdp_chain_",n,".Rdata"))
```

##### Step 3: Combine chains and extract signatures

``` r
options(stringsAsFactors = F)
library(hdp)
library("RColorBrewer")
library(dplyr)

chlist <- vector("list", 20)
for (i in 1:20){
  if(file.exists(paste0("hdp_chain_",i,".Rdata"))){
    chlist[[i]] <- readRDS(paste0("hdp_chain_",i,".Rdata"))
  }
}
if(any(unlist(lapply(chlist,is.null)))) chlist=chlist[-which(unlist(lapply(chlist,is.null)))]

mut_example_multi <- hdp_multi_chain(chlist)
pdf("QC_plots_chain.pdf") 
par(mfrow=c(2,2), mar=c(4, 4, 2, 1))
p1 <- lapply(chains(mut_example_multi), plot_lik, bty="L", start=1000)
p2 <- lapply(chains(mut_example_multi), plot_numcluster, bty="L")
p3 <- lapply(chains(mut_example_multi), plot_data_assigned, bty="L")
dev.off()

mut_example_multi <- hdp_extract_components(mut_example_multi)
saveRDS(mut_example_multi,"HDP_multi_chain.Rdata")

pdf("muts_attributed.pdf")
plot_comp_size(mut_example_multi, bty="L")
dev.off()

#Trinucleotide labels for plotting, in the same order as the HDP input (see Step 2)
tinuc_sort <- c("A[C>A]A","A[C>A]C","A[C>A]G","A[C>A]T","C[C>A]A","C[C>A]C","C[C>A]G","C[C>A]T","G[C>A]A","G[C>A]C","G[C>A]G","G[C>A]T","T[C>A]A","T[C>A]C","T[C>A]G","T[C>A]T","A[C>G]A","A[C>G]C","A[C>G]G","A[C>G]T","C[C>G]A","C[C>G]C","C[C>G]G","C[C>G]T","G[C>G]A","G[C>G]C","G[C>G]G","G[C>G]T","T[C>G]A","T[C>G]C","T[C>G]G","T[C>G]T","A[C>T]A","A[C>T]C","A[C>T]G","A[C>T]T","C[C>T]A","C[C>T]C","C[C>T]G","C[C>T]T","G[C>T]A","G[C>T]C","G[C>T]G","G[C>T]T","T[C>T]A","T[C>T]C","T[C>T]G","T[C>T]T","A[T>A]A","A[T>A]C","A[T>A]G","A[T>A]T","C[T>A]A","C[T>A]C","C[T>A]G","C[T>A]T","G[T>A]A","G[T>A]C","G[T>A]G","G[T>A]T","T[T>A]A","T[T>A]C","T[T>A]G","T[T>A]T","A[T>C]A","A[T>C]C","A[T>C]G","A[T>C]T","C[T>C]A","C[T>C]C","C[T>C]G","C[T>C]T","G[T>C]A","G[T>C]C","G[T>C]G","G[T>C]T","T[T>C]A","T[T>C]C","T[T>C]G","T[T>C]T","A[T>G]A","A[T>G]C","A[T>G]G","A[T>G]T","C[T>G]A","C[T>G]C","C[T>G]G","C[T>G]T","G[T>G]A","G[T>G]C","G[T>G]G","G[T>G]T","T[T>G]A","T[T>G]C","T[T>G]G","T[T>G]T")
trinuc_context <- tinuc_sort
group_factor <- as.factor(rep(c("C>A", "C>G", "C>T", "T>A", "T>C", "T>G"),
                              each=16))
mut_colours=c("dodgerblue","black","red","grey70","olivedrab3","plum2")

for (i in 0:mut_example_multi@numcomp){
  pdf(paste0("hdp_component_",i,".pdf"),width=12,height=4)
  plot_comp_distn(mut_example_multi, cat_names=trinuc_context,
                  grouping=group_factor, col=mut_colours,comp=i,
                  col_nonsig="grey80", show_group_labels=TRUE)
  dev.off()
}

nb.cols <- 20
mycolors <- colorRampPalette(brewer.pal(12, "Paired"))(nb.cols)

plot_dp_comp_exposure(mut_example_multi,
                      dpindices=2:4, incl_numdata_plot=FALSE,
                      col=mycolors,
                      incl_nonsig=TRUE, cex.names=0.8,
                      ylab_exp = 'Signature exposure', leg.title = 'Signature')

#Output: rows of mean_assignment_hdp.txt are HDP nodes in tree order (root, tumour groups, then patients
#in the order of tumour_group_key.txt sorted by Tumour_group, Patient)
mean_assignment=as.data.frame(comp_dp_distn(mut_example_multi)$mean)
write.table(mean_assignment,"mean_assignment_hdp.txt")
mean_sigs=as.data.frame(t(comp_categ_distn(mut_example_multi)$mean))
write.table(mean_sigs,"hdp_sigs.txt")
```

### Decomposition

#### Correlation / consensus analysis

De novo signatures from HDP and SigProfiler (4-signature solution) were
compared with each other and with COSMIC v3.4 reference signatures
(GRCh37) using cosine similarity.

``` r
library(lsa)
library(lattice)
library(dplyr)

tinuc_sort <- c("A[C>A]A","A[C>A]C","A[C>A]G","A[C>A]T","C[C>A]A","C[C>A]C","C[C>A]G","C[C>A]T","G[C>A]A","G[C>A]C","G[C>A]G","G[C>A]T","T[C>A]A","T[C>A]C","T[C>A]G","T[C>A]T","A[C>G]A","A[C>G]C","A[C>G]G","A[C>G]T","C[C>G]A","C[C>G]C","C[C>G]G","C[C>G]T","G[C>G]A","G[C>G]C","G[C>G]G","G[C>G]T","T[C>G]A","T[C>G]C","T[C>G]G","T[C>G]T","A[C>T]A","A[C>T]C","A[C>T]G","A[C>T]T","C[C>T]A","C[C>T]C","C[C>T]G","C[C>T]T","G[C>T]A","G[C>T]C","G[C>T]G","G[C>T]T","T[C>T]A","T[C>T]C","T[C>T]G","T[C>T]T","A[T>A]A","A[T>A]C","A[T>A]G","A[T>A]T","C[T>A]A","C[T>A]C","C[T>A]G","C[T>A]T","G[T>A]A","G[T>A]C","G[T>A]G","G[T>A]T","T[T>A]A","T[T>A]C","T[T>A]G","T[T>A]T","A[T>C]A","A[T>C]C","A[T>C]G","A[T>C]T","C[T>C]A","C[T>C]C","C[T>C]G","C[T>C]T","G[T>C]A","G[T>C]C","G[T>C]G","G[T>C]T","T[T>C]A","T[T>C]C","T[T>C]G","T[T>C]T","A[T>G]A","A[T>G]C","A[T>G]G","A[T>G]T","C[T>G]A","C[T>G]C","C[T>G]G","C[T>G]T","G[T>G]A","G[T>G]C","G[T>G]G","G[T>G]T","T[T>G]A","T[T>G]C","T[T>G]G","T[T>G]T")

#Load de novo signatures and combine into one df
hdp_sigs<-read.table("hdp_sigs.txt") #HDP output (Step 3)
rownames(hdp_sigs)<-tinuc_sort

sig.4<-read.table("sigOut/SBS96/All_Solutions/SBS96_4_Signatures/Signatures/SBS96_S4_Signatures.txt", header = T, row.names = 1) #SigProfilerExtractor 4-signature solution
colnames(sig.4) <- paste0(colnames(sig.4), "_s4")

sigpro.sigs<-sig.4

ref=read.table("COSMIC_v3.4_SBS_GRCh37.txt", header = T, row.names = 1) 

hdp_sigs <- hdp_sigs[tinuc_sort, ]
sigpro.sigs <- sigpro.sigs[tinuc_sort, ]
ref <- ref[tinuc_sort, ]

all(rownames(hdp_sigs) == tinuc_sort)
all(rownames(sigpro.sigs) == tinuc_sort) 
all(rownames(ref) == tinuc_sort)

all_sigs<-cbind(hdp_sigs, sigpro.sigs)

#Normalise reference to compare to de novo signatures
ref=apply(ref,2,as.numeric)
ref[is.na(ref)|ref==0]=0.00001
ref=t(t(ref)/colSums(ref)) #each signature sums to 1

#A) Cosine similarities amongst de novo signatures
cosine_matrix=data.frame(matrix(nrow=ncol(all_sigs), ncol=ncol(all_sigs)))
rownames(cosine_matrix)=colnames(all_sigs)
colnames(cosine_matrix)=colnames(all_sigs)

for (n in 1:nrow(cosine_matrix)) {
  for (m in 1:ncol(cosine_matrix)) {
    cosine_matrix[n, m] <- cosine(x = all_sigs[, rownames(cosine_matrix)[n]],
                                  y = all_sigs[, colnames(cosine_matrix)[m]])
  }
}

breaks <- c(0, 0.85, 0.9, 1)
colors <- c("white", "orange", "purple")

pdf("all_vs_all_denovo_cosine_similarities.pdf", height=15, width=25)
levelplot(
  t(cosine_matrix[dim(cosine_matrix)[1]:1,]), 
  col.regions = colors,
  at = breaks,
  aspect = "fill", 
  scales = list(x = list(rot = 90))
)
dev.off()

#B) Cosine similarities between de novo signatures and COSMIC signatures
cosine_matrix=data.frame(matrix(nrow=ncol(all_sigs), ncol=ncol(ref)))
rownames(cosine_matrix)=colnames(all_sigs)
colnames(cosine_matrix)=colnames(ref)

for (n in 1:nrow(cosine_matrix)) {
  for (m in 1:ncol(cosine_matrix)) {
    cosine_matrix[n,m] <- cosine(x=all_sigs[,rownames(cosine_matrix)[n]],
                                 y=ref[,colnames(cosine_matrix)[m]])
  }
}

write.table(cosine_matrix, "cosine_similarities_cosmic.txt",sep="\t",quote=F)

pdf("all_vs_cosmic_similarities.pdf", height=15, width=25)
levelplot(t(cosine_matrix[dim(cosine_matrix)[1]:1,]),col.regions=colors, aspect="fill", at = breaks, scales=list(x=list(rot=90)))
dev.off()
```

HDP extracted 7 de novo signatures and SigProfiler 4. Using HDP as the
reference, each HDP signature was compared with the SigProfiler
signatures and with COSMIC v3.4 signatures. HDP signatures with cosine
similarity ≥0.9 to either a SigProfiler signature or a COSMIC signature
were retained for decomposition (HDP1–HDP4). The remaining three HDP
signatures met neither criterion and were excluded.

#### Decomposition of HDP signatures into COSMIC signatures

The 4 consensus HDP signatures were decomposed into COSMIC v3.4
signatures with SigProfilerAssignment, resulting in SBS1, SBS5, SBS8,
SBS31, SBS34, SBS35 and SBS39.

##### HDP output reformatting

``` r
library(dplyr)
library(stringr)

mutations=read.table("trinuc_mut_mat.txt", header=T,check.names =F, sep="\t",quote = "", row.names=1)
tinuc_sort <- c("A[C>A]A","A[C>A]C","A[C>A]G","A[C>A]T","C[C>A]A","C[C>A]C","C[C>A]G","C[C>A]T","G[C>A]A","G[C>A]C","G[C>A]G","G[C>A]T","T[C>A]A","T[C>A]C","T[C>A]G","T[C>A]T","A[C>G]A","A[C>G]C","A[C>G]G","A[C>G]T","C[C>G]A","C[C>G]C","C[C>G]G","C[C>G]T","G[C>G]A","G[C>G]C","G[C>G]G","G[C>G]T","T[C>G]A","T[C>G]C","T[C>G]G","T[C>G]T","A[C>T]A","A[C>T]C","A[C>T]G","A[C>T]T","C[C>T]A","C[C>T]C","C[C>T]G","C[C>T]T","G[C>T]A","G[C>T]C","G[C>T]G","G[C>T]T","T[C>T]A","T[C>T]C","T[C>T]G","T[C>T]T","A[T>A]A","A[T>A]C","A[T>A]G","A[T>A]T","C[T>A]A","C[T>A]C","C[T>A]G","C[T>A]T","G[T>A]A","G[T>A]C","G[T>A]G","G[T>A]T","T[T>A]A","T[T>A]C","T[T>A]G","T[T>A]T","A[T>C]A","A[T>C]C","A[T>C]G","A[T>C]T","C[T>C]A","C[T>C]C","C[T>C]G","C[T>C]T","G[T>C]A","G[T>C]C","G[T>C]G","G[T>C]T","T[T>C]A","T[T>C]C","T[T>C]G","T[T>C]T","A[T>G]A","A[T>G]C","A[T>G]G","A[T>G]T","C[T>G]A","C[T>G]C","C[T>G]G","C[T>G]T","G[T>G]A","G[T>G]C","G[T>G]G","G[T>G]T","T[T>G]A","T[T>G]C","T[T>G]G","T[T>G]T")
mutations <- mutations[tinuc_sort]

key_table=read.table("tumour_group_key.txt", header=T, check.names=FALSE, sep="\t",quote = "")
key_table <- key_table %>%
  arrange(Tumour_group, Patient)

mutations <- mutations[key_table$Patient, ]
mutations<-t(mutations)

#Get rows in the same order as SigProfiler
sigpro<-read.table("Samples.txt", header = T, row.names = 1) #SigProfilerExtractor input matrix
mutations <- mutations[rownames(sigpro), ]
MutationType <- rownames(mutations)
msig2 <- cbind(MutationType = MutationType, mutations)
write.table(msig2,'hdp_matrix_converted2sigpro.txt',sep='\t', quote=FALSE, row.names=FALSE)

#HDP signatures in SigProfiler format: keep the 4 consensus signatures
#(X0 = HDP component 0, mutations not assigned to any signature; X5-X7 not supported by SigProfiler or COSMIC)
df<-read.table('hdp_sigs.txt', header=T)
rownames(df)<-tinuc_sort
df <- df[rownames(sigpro), ]
df <- df %>% dplyr::select(-X0, -X5, -X6, -X7)
df <- cbind(MutationType = MutationType, df)
colnames(df)<-c('MutationType', 'HDP1', 'HDP2', 'HDP3', 'HDP4')
write.table(df, 'hdp_sigs_sorted.txt', sep='\t', row.names=FALSE,quote=FALSE)
```

##### SigProfilerAssignment decomposition

SigProfilerAssignment v\[X\] (Python 3.11.6).

``` python
from SigProfilerAssignment import Analyzer as Analyze
Analyze.decompose_fit(
  samples="Samples.txt", #SigProfiler mutation matrix: samples in columns, mutation types (e.g. A[C>A]A) in rows
  output="Sigpro_deconvolution", #output directory
  input_type="matrix", 
  signatures="hdp_sigs_sorted.txt", #HDP1-HDP4 consensus de novo signatures
  signature_database = "COSMIC_v3.4_SBS_GRCh37.txt", 
  genome_build="GRCh37",
  verbose=False, make_plots=False,
  new_signature_thresh_hold=0.9)
```

#### Summary

Consensus de novo signatures, their best-matching SigProfiler signature,
matching COSMIC signatures and COSMIC decomposition (cosine similarities
from `cosine_similarities_cosmic.txt` and the all-vs-all comparison.
Decomposition from SigProfilerAssignment).

| HDP signature | SigProfiler signature | Cosine similarity (≥0.9) | COSMIC signatures (≥0.9) | COSMIC decomposition |
|----|----|----|----|----|
| HDP1 | SBSA | 0.99 | SBS31 / SBS35 (0.91 / 0.90) | SBS31 + SBS35 |
| HDP2 | SBSB | 0.99 | – | SBS1 + SBS5 + SBS34 |
| HDP3 | SBSD | 0.98 | SBS8 (0.90) | SBS8 |
| HDP4 | SBSC | 0.94 | – | SBS1 + SBS5 + SBS39 |

### Assignment

#### Sample assignment

Signatures were assigned to individual samples with
SigProfilerAssignment, using the COSMIC v3.4 signatures identified in
the decomposition step (SBS1, SBS5, SBS8, SBS31, SBS34, SBS35 and
SBS39). To avoid overfitting, assignment was restricted to samples with
at least 50 SNVs.

SigProfilerMatrixGenerator v1.2.30; SigProfilerAssignment v\[X\] (Python
3.11.6).

1.  Generate the mutation matrix for the samples to be assigned.

``` bash
# Run within matrix_vcfs/, containing the VCFs of samples with >=50 SNVs
SigProfilerMatrixGenerator matrix_generator xam_assign GRCh37 ./
```

2.  Assign signatures to samples.

``` python
from SigProfilerAssignment import Analyzer as Analyze
signatures="decompose_solution_sigs/combined_signatures.txt" #COSMIC v3.4 profiles of the 7 decomposed signatures; mutation types (e.g. A[C>A]A) in rows
samples="matrix_vcfs/output/SBS/xam_assign.SBS96.all" #SigProfilerMatrixGenerator output
output="Sample_assignment" #output directory
Analyze.cosmic_fit(samples, output, signature_database=signatures, genome_build="GRCh37", verbose=False, collapse_to_SBS96 = False)
```
