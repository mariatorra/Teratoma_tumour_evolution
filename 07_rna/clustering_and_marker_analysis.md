RNAseq clustering and marker analysis
================

## Data processing

``` r
library(dplyr)
library(tidyr)
library(reshape2)
library(ggplot2)
library(tidyverse)
library(Seurat)
library(PCAtools)
library(edgeR)
library(DESeq2)

#Input data

# metadataRNA: metadata needs to be loaded to run the script
# counts.df: Raw counts matrix needs to be loaded to run the script

#Data processing
qc.df.flt<- metadataRNA %>% mutate(histology_level2 = if_else(histology_level2 == "neural", paste0(histology_level2, "_", lcm_cut_maturity), histology_level2)) %>% mutate(histology_level2 = if_else(histology_level2 == "epithelium", paste0(histology_level2, "_", histology_level1), histology_level2)) 

counts.df<-readRDS("./counts_matrix_all.RDS")
subset.df<-counts.df[,colnames(counts.df)%in% qc.df.flt$sample_id]
rownames(qc.df.flt)<-qc.df.flt$sample_id
metadata <- qc.df.flt[colnames(subset.df), ] #get samples in same order 
all(rownames(metadata) == colnames(subset.df)) #check it worked

#Remove low counts & mitochondrial/ribosomal genes
mt.genes <- rownames(subset.df)[grepl("^MT-", rownames(subset.df))]
ribo.genes<-rownames(subset.df)[grepl("^RPS|^RPL", rownames(subset.df))]
drop.genes<-c(mt.genes,ribo.genes)

filtered_df <- subset.df[!(rownames(subset.df) %in% drop.genes), , drop = FALSE]

#Convert df to matrix 
subset.mtx<-as.matrix(filtered_df)
storage.mode(subset.mtx) <- "integer"

#Create DESeq object
sbs <- DESeqDataSetFromMatrix(countData = subset.mtx,
                              colData = metadata,
                              design= ~ histology_level2)
#Remove low counts genes
keep <- rowSums(counts(sbs) >= 10) >= 3 #in at least X samples >= 10 reads
subset.mtx<-subset.mtx[keep,] 
```

## Clustering and marker analysis

``` r
#EdgeR normalisation
dge_TMM<-DGEList(counts = subset.mtx)
dge_TMM<-calcNormFactors(dge_TMM, method = 'TMM')
edger.df <-cpm(dge_TMM, log=TRUE, prior.count=4)

#Obtain top 1000 variable genes
var_genes <- apply(edger.df , 1, var)
select_var <- names(sort(var_genes, decreasing=TRUE))[1:1000]
topvar.genes<-list(select_var)

#Subset counts matrix
topvar_data <- edger.df[select_var,]
dim(topvar_data)

#PCA on top variable genes
topvar_data<-as.matrix(topvar_data)
cell_obj <- CreateSeuratObject(counts = topvar_data, meta.data = metadata)
cell_obj <- SetAssayData(cell_obj, layer = "data", new.data = as.matrix(topvar_data))
cell_obj<- ScaleData(object = cell_obj, features = select_var)
cell_obj <- RunPCA(object = cell_obj, features = select_var, verbose=F)

#Select number of PCs: Horn's parallel analysis
scaled <- GetAssayData(cell_obj, layer = "scale.data")
set.seed(42)
pa <- parallelPCA(scaled, max.rank = 50, niters = 100)
n.pcs <- pa$n
message("PCs retained (parallel analysis): ", n.pcs)

p.elbow <- ElbowPlot(cell_obj, ndims = 50) + geom_vline(xintercept = n.pcs + 0.5, linetype = "dashed", colour = "red")

#UMAP & clustering at resolution 2.3
cell_obj <- FindNeighbors(cell_obj, dims = 1:n.pcs, verbose = FALSE)
cell_obj <- FindClusters(cell_obj, resolution = 2.3, verbose = FALSE)
cell_obj <- RunUMAP(cell_obj, dims = 1:n.pcs, verbose = FALSE)

cell_obj$histology_level2 <- metadata[colnames(cell_obj), "histology_level2"]
Idents(cell_obj) <- "RNA_snn_res.2.3"
cluster_sample_df <- data.frame(sample_id = names(Idents(cell_obj)),
                                cluster   = as.character(Idents(cell_obj)))
write.csv(cluster_sample_df, "./clust_res2.3_assignment.csv")


#Extract top 25 markers per cluster

#Marker object: all filtered genes, data = ln(1 + TMM-CPM) so fold changes and pct are valid
mark_obj <- CreateSeuratObject(counts = subset.mtx, meta.data = metadata)
mark_obj <- SetAssayData(mark_obj, layer = "data", new.data = log1p(cpm(dge_TMM, log = FALSE)))
Idents(mark_obj) <- factor(cell_obj$RNA_snn_res.2.3[colnames(mark_obj)])

all_markers_res2.3 <- FindAllMarkers(mark_obj, only.pos = TRUE, min.pct = 0.1, logfc.threshold = 0.25)
top25_markers_res2.3 <- all_markers_res2.3 %>% filter(pct.1 > pct.2) %>% mutate(combined_score = avg_log2FC * -log10(pmax(p_val_adj, .Machine$double.xmin))) %>% group_by(cluster) %>% slice_max(order_by = combined_score, n = 25) %>% ungroup()
write.csv(top25_markers_res2.3, "./clust_res2.3_markers.csv")
```
