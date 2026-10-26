RNAseq differential gene expression (DGE) and gene set enrichment
analysis (GSEA)
================

## Comparison 1: Immature neural vs mature neural

Code run to perform DGE analysis between immature neural cuts and mature
neural lcm cuts in primary treatment-naive teratomas.

``` r
library(dplyr)
library(limma)
library(edgeR)
library(variancePartition)
library(org.Hs.eg.db)
library(msigdbr)
library(fgsea)

#Input data

# counts.df: raw counts matrix 
# metadataRNA: RNA metadata
# cluster.info: cluster sample assignments

# Data pre-processing

dge.meta<-metadataRNA %>% left_join(cluster.info, by = "sample_id")

#Create comparison metadata and define dge design
input.meta <- dge.meta %>% filter(tumour_sample == "Primary") %>% filter(!tumour_group_level3 %in% c("IT_post_chemo_residual_of_YST", "MT (post-chemo residual of ?)", "MT (part of MMGCT: MT with 1-2% YST)")) %>% filter(cluster %in% c(4,7)) %>%
  mutate(dge_groups = if_else(cluster == 4, "mature", "immature")) %>%
  mutate(dge_groups = factor(dge_groups, levels = c("mature", "immature"))) %>%
  dplyr::select(sample_id, patient_id, dge_groups)

design <- ~ dge_groups + (1|patient_id)

#Data processing for DGE
rownames(input.meta) <- input.meta$sample_id
subset.df<-counts.df %>% dplyr::select(all_of(input.meta$sample_id))
input.meta <- input.meta[colnames(subset.df), ] #get samples in same order 
mt.genes <- rownames(subset.df)[grepl("^MT-", rownames(subset.df))]
ribo.genes<-rownames(subset.df)[grepl("^RP[SL][0-9]+[AXY]?[0-9]*$|^RPLP[0-2]$|^RPSA$", rownames(subset.df))]
drop.genes<-c(mt.genes,ribo.genes)
filtered_df <- subset.df[!(rownames(subset.df) %in% drop.genes), , drop = FALSE]
subset.mtx<-as.matrix(filtered_df)
storage.mode(subset.mtx) <- "numeric"

dge <- DGEList(counts = subset.mtx)
keep.exprs <- filterByExpr(dge, group = input.meta[["dge_groups"]])
dge.filt <- dge[keep.exprs,]
print(dim(dge.filt))
dge.filt<-calcNormFactors(dge.filt, method="TMM")

#DGE
vobjDream <- voomWithDreamWeights(dge.filt, design, input.meta)
fitmm <- dream(vobjDream, design, input.meta)
fitmm <- variancePartition::eBayes(fitmm)
res<-variancePartition::topTable(fitmm, coef = "dge_groupsimmature", number = Inf, adjust.method = "BH")
res<-res %>% dplyr::arrange(desc(logFC > 0), adj.P.Val)
signif.res<-res %>% filter(adj.P.Val<0.05) %>% filter(logFC < -2 | logFC > 2) 
write.csv(res, file = "./DREAM_results.csv"), row.names = T)
write.csv(signif.res, file = ("./signif_results_DREAM_res_model.csv"), row.names = T)

#GSEA
universeList <- rownames(res)
allGenes.gene.name <- unique(universeList)
universeTab <- AnnotationDbi::select(org.Hs.eg.db, keys = allGenes.gene.name, keytype = "SYMBOL", columns = "ENTREZID") %>%
  filter(!is.na(ENTREZID)) %>% dplyr::rename(external_gene_name = SYMBOL, entrezgene_id = ENTREZID)
gsea.entrez <- universeTab %>% distinct(external_gene_name, .keep_all = TRUE)

res$external_gene_name<-rownames(res)
  if (ncol(res) == 8) {
    colnames(res) <- c("logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B", "z.std", "external_gene_name")
  } else if (ncol(res) == 7) {
    colnames(res) <- c("logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B" , "external_gene_name")
  } else {
    stop("Unexpected number of columns in 'data'.")
  }
res.gsea <- res
res.gsea$external_gene_name <- rownames(res.gsea)
res.gsea <- res.gsea %>% filter(external_gene_name %in% gsea.entrez$external_gene_name)
res.enz <- merge(res.gsea, gsea.entrez)
res.enz.uq <- res.enz %>% distinct(entrezgene_id, .keep_all = TRUE)

# Rank genes
rankings <- sign(res.enz.uq$logFC)*(-log10(res.enz.uq$P.Value)) # we will use the signed p values from DGE as ranking
names(rankings) <- res.enz.uq$entrezgene_id
rankings <- sort(rankings, decreasing = TRUE)

#Hallmark sets
hallmark_sets <- msigdbr::msigdbr(species = "Homo sapiens", category = "H")
hallmark_sets.flt<-hallmark_sets %>% filter(entrez_gene %in% res.enz.uq$entrezgene_id) 

#convert hallmark sets to list
gene.sets<-unique(hallmark_sets.flt$gs_name)
H.gsea<-list()
  for (i in 1:length(gene.sets)){
    temp<- hallmark_sets.flt %>% filter(gs_name %in% gene.sets[i])
    H.gsea[[i]]<-as.character(temp$entrez_gene)
    names(H.gsea)[[i]]<-unique(temp$gs_name)
  }

#Combine all sets
all.sets<-c(H.gsea)
# Run GSEA
set.seed(312)
fgsea_res <- fgsea(pathways = all.sets,
                     stats = rankings,
                     scoreType = "std",
                     minSize = 10,
                     maxSize = 500,
                   nPermSimple = 100000)

# Filter significant pathways & save
fgsea.res.out<-fgsea_res %>% dplyr::mutate(dplyr::across(where(is.list), ~ vapply(.x, function(y) paste(y, collapse=";"), FUN.VALUE=character(1)))) %>% arrange(padj)
write.csv(fgsea.res.out, file = "./all_gsea_results.csv", row.names = FALSE)

significant <- fgsea_res %>% filter(padj < 0.05) %>% arrange(desc(NES))
significant.out <- significant %>% dplyr::mutate(dplyr::across(where(is.list), ~ vapply(.x, function(y) paste(y, collapse=";"), FUN.VALUE=character(1))))
if (nrow(significant) > 0) {
  write.csv(significant.out, file = "./significant_gsea_results.csv", row.names = FALSE)}
```

## Comparison 2: Gonadal vs non-gonadal

Code run to perform DGE analysis between gonadal and non-gonadal lcm
cuts in primary treatment-naive teratomas.

``` r
library(dplyr)
library(limma)
library(edgeR)
library(variancePartition)

#Input data

# counts.df: raw counts matrix 
# metadataRNA: RNA metadata
# cluster.info: cluster sample assignments

#Data pre-processing

dge.meta<-metadataRNA %>% left_join(cluster.info, by = "sample_id")

#Create comparison metadata and define dge design
input.meta <- dge.meta %>% filter(tumour_sample == "Primary") %>% filter(tumour_group_level1!="GCT_other") %>% filter(!tumour_group_level3 %in% c("IT_post_chemo_residual_of_YST", "MT (post-chemo residual of ?)", "MT (part of MMGCT: MT with 1-2% YST)")) %>% mutate(dge_groups=factor(site_of_primary, levels = c("non-gonadal", "gonadal"))) %>% dplyr::select(sample_id, patient_id, dge_groups,cluster)

design <- ~ dge_groups + (1|patient_id) + (1|cluster)

#Data processing for DGE
rownames(input.meta) <- input.meta$sample_id
subset.df<-counts.df %>% dplyr::select(all_of(input.meta$sample_id))
input.meta <- input.meta[colnames(subset.df), ] #get samples in same order 
mt.genes <- rownames(subset.df)[grepl("^MT-", rownames(subset.df))]
ribo.genes<-rownames(subset.df)[grepl("^RP[SL][0-9]+[AXY]?[0-9]*$|^RPLP[0-2]$|^RPSA$", rownames(subset.df))]
drop.genes<-c(mt.genes,ribo.genes)
filtered_df <- subset.df[!(rownames(subset.df) %in% drop.genes), , drop = FALSE]
subset.mtx<-as.matrix(filtered_df)
storage.mode(subset.mtx) <- "numeric"

dge <- DGEList(counts = subset.mtx)
keep.exprs <- filterByExpr(dge, group = input.meta[["dge_groups"]])
dge.filt <- dge[keep.exprs,]
print(dim(dge.filt))
dge.filt<-calcNormFactors(dge.filt, method="TMM")

#DGE
vobjDream <- voomWithDreamWeights(dge.filt, design, input.meta)
fitmm <- dream(vobjDream, design, input.meta)
fitmm <- variancePartition::eBayes(fitmm)
res<-variancePartition::topTable(fitmm, coef = "dge_groupsgonadal", number = Inf, adjust.method = "BH")
res<-res %>% dplyr::arrange(desc(logFC > 0), adj.P.Val)
signif.res<-res %>% filter(adj.P.Val<0.05) %>% filter(logFC < -2 | logFC > 2) 
write.csv(res, file = "./DREAM_results.csv", row.names = T)
write.csv(signif.res, file = "./signif_results_DREAM_res_model.csv", row.names = T)
```
