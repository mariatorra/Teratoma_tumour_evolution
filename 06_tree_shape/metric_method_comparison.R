#!/usr/bin/env Rscript
# ===========================================================================
# SEPARATE (exploratory) analysis - does NOT touch manuscript_figures.R.
#
# 4-panel figure (cancer-likeness score, Pybus-Harvey gamma, internal/terminal
# ratio, trunk fraction) x 3 cohorts (Developmental / Teratoma / GCT), under
# three metric definitions, each with Kruskal-Wallis + BH pairwise Wilcoxon:
#
#   M1  current            : all metrics on the outgroup-rooted tree.
#   M2  outgroup removed    : the Ancestral outgroup TIP is dropped but the
#        germline root/trunk is kept, so only the internal/terminal ratio changes
#        (its zero-length outgroup pendant is removed); gamma and trunk fraction
#        are unchanged (removing a depth-0 tip does not move node depths).
#   M3  outgroup + trunk    : as M2 but the trunk (root->MRCA stem) is ALSO
#        removed from the internal/terminal ratio (within-clade ratio). gamma and
#        trunk fraction unchanged; trunk fraction is always the rooted value.
#
# Per unit: 5-tip subsample x 100, per-unit median; score = mean z of the three
# component metrics (z-scored on the pooled developmental + GCT reference).
#
# Run:  Rscript metric_method_comparison.R      (needs ape, dplyr, ggplot2)
# ===========================================================================
suppressPackageStartupMessages({ library(ape); library(dplyr); library(ggplot2) })
theme_set(theme_bw(base_size = 12))
suppressWarnings({ try(update_geom_defaults("text", list(family="")), silent=TRUE)
                   try(update_geom_defaults("label", list(family="")), silent=TRUE) })

## ---- INPUT FILES (code-only repo; point to your locally-obtained data) ----
COORENS_DIR <- "path/to/reference_trees/coorens2021"   # developmental reference trees (*.tree)
OLIVER_DIR  <- "path/to/reference_trees/oliver2022"    # malignant GCT reference trees (*.tree)
TERA_GLOB   <- "path/to/rooted_trees/PD*/PD*_snv_tree_with_branch_length.tree"  # teratoma SNV trees
IDMAP       <- "path/to/paper_id_map.csv"              # PD id -> paper id
OUTDIR      <- "metric_method_comparison_output"; dir.create(OUTDIR, showWarnings=FALSE, recursive=TRUE)
OUTGROUP<-"Ancestral"; TARGET_N<-5; N_REPS<-100; MIN_TIPS<-6
DROP_TIPS<-c("PD48838f_lo0041"); set.seed(7)
COH <- c("Developmental","Teratoma","Malignant GCT")

# ---- metrics ----------------------------------------------------------------
trunk_fraction <- function(tr){                         # stem / mean root-to-tip (rooted)
  root<-Ntip(tr)+1L; kids<-tr$edge[tr$edge[,1]==root,2]
  anc<-match(OUTGROUP,tr$tip.label); tc<-if(!is.na(anc)) kids[kids!=anc] else kids
  if(length(tc)!=1) return(NA_real_)
  stem<-as.numeric(tr$edge.length[tr$edge[,2]==tc])
  tip_d<-node.depth.edgelength(tr)[seq_len(Ntip(tr))]; if(!is.na(anc)) tip_d<-tip_d[-anc]
  denom<-mean(tip_d); if(!is.finite(denom)||denom==0) return(NA_real_); stem/denom
}
gamma_stat <- function(tr){
  d<-node.depth.edgelength(tr); internal<-sort(d[(Ntip(tr)+1):length(d)])
  dd<-c(internal,max(d[1:Ntip(tr)])); g<-diff(dd); if(length(g)<2) return(NA_real_)
  js<-2:(length(g)+1); Tsum<-sum(js*g)
  inner<-sum(vapply(2:length(g),function(i) sum(js[1:(i-1)]*g[1:(i-1)]),numeric(1)))
  den<-Tsum*sqrt(1/(12*(length(g)-1))); if(!is.finite(den)||den==0) return(NA_real_)
  v<-(inner/(length(g)-1)-Tsum/2)/den; if(is.finite(v)) v else NA_real_
}
# three internal/terminal variants on the outgroup-rooted tree
itr_variants <- function(tr){
  root<-Ntip(tr)+1L; parent<-tr$edge[,1]; child<-tr$edge[,2]; L<-tr$edge.length
  is_term<-child<=Ntip(tr)
  anc<-match(OUTGROUP,tr$tip.label); is_out<-is_term & (!is.na(anc) & child==anc)
  is_stem<-(parent==root) & (!is_term)                  # internal edge off the root = trunk
  f<-function(intn,trm){ if(length(intn)==0||length(trm)==0) return(NA_real_)
                         mt<-mean(trm); if(!is.finite(mt)||mt==0) return(NA_real_); mean(intn)/mt }
  c(i1 = f(L[!is_term],            L[is_term]),            # current
    i2 = f(L[!is_term],            L[is_term & !is_out]),  # outgroup removed (trunk kept)
    i3 = f(L[!is_term & !is_stem], L[is_term & !is_out]))  # outgroup + trunk removed (within-clade)
}
read_one<-function(p){ tr<-read.tree(p); dr<-intersect(DROP_TIPS,tr$tip.label); if(length(dr)) tr<-drop.tip(tr,dr)
  tr<-multi2di(tr); tr$edge.length[!is.finite(tr$edge.length)]<-0; tr }
load_cohort<-function(paths,cohort,lab){ out<-list()
  for(p in paths){ tr<-tryCatch(read_one(p),error=function(e)NULL); if(is.null(tr)) next
    if(sum(tr$tip.label!=OUTGROUP)>=MIN_TIPS) out[[length(out)+1]]<-list(cohort=cohort,label=lab(p),tree=tr) }; out }
coorens_group<-function(l) if(grepl("^PD[0-9]+$",l)) "coorens_panbody" else "coorens_organ"

coorens<-load_cohort(list.files(COORENS_DIR,"\\.tree$",full.names=TRUE),"coorens",\(p) sub("\\.tree$","",basename(p)))
oliver <-load_cohort(list.files(OLIVER_DIR,"\\.tree$",full.names=TRUE),"oliver", \(p) sub("\\.tree$","",basename(p)))
for(i in seq_along(coorens)) coorens[[i]]$cohort<-coorens_group(coorens[[i]]$label)
biopsy_of<-function(tip) sub("^(PD[0-9]+[a-z]).*$","\\1",tip)
tera<-list()
for(p in Sys.glob(TERA_GLOB)){ tr<-tryCatch(read_one(p),error=function(e)NULL); if(is.null(tr)) next
  real<-setdiff(tr$tip.label,OUTGROUP); bb<-split(real,biopsy_of(real)); bb<-bb[grepl("^PD[0-9]+[a-z]$",names(bb))]
  for(b in names(bb)){ tips<-bb[[b]]; if(length(tips)<MIN_TIPS) next
    keep<-if(OUTGROUP%in%tr$tip.label) c(tips,OUTGROUP) else tips
    tera[[length(tera)+1]]<-list(cohort="teratoma",label=b,tree=keep.tip(tr,keep)) } }
trees<-c(coorens,oliver,tera)
pmap<-tryCatch(read.csv(IDMAP,stringsAsFactors=FALSE),error=function(e)NULL)
paper_of<-function(x){ if(is.null(pmap)) return(x); m<-setNames(pmap$paper_id,pmap$id); ifelse(x%in%names(m),unname(m[x]),x) }
is_relapse<-function(l) grepl("_R$",paper_of(l))
disp<-function(c) factor(c(coorens_organ="Developmental",coorens_panbody="Developmental",
                           oliver="Malignant GCT",teratoma="Teratoma")[as.character(c)], levels=COH)

# ---- per-unit medians (exclude teratoma relapse to match the main cohort fig) -
unit_vals<-function(e){
  tr<-e$tree; real<-setdiff(tr$tip.label,OUTGROUP); has<-OUTGROUP%in%tr$tip.label
  m<-do.call(rbind,lapply(seq_len(N_REPS),function(r){
    s<-sample(real,TARGET_N); rooted<-keep.tip(tr,if(has) c(s,OUTGROUP) else s)
    iv<-itr_variants(rooted)
    data.frame(tf=trunk_fraction(rooted), gamma=gamma_stat(rooted), i1=iv["i1"], i2=iv["i2"], i3=iv["i3"]) }))
  data.frame(cohort=e$cohort, label=e$label,
             tf=median(m$tf,na.rm=TRUE), gamma=median(m$gamma,na.rm=TRUE),
             i1=median(m$i1,na.rm=TRUE), i2=median(m$i2,na.rm=TRUE), i3=median(m$i3,na.rm=TRUE))
}
keep_units<-Filter(function(e) !(e$cohort=="teratoma" & is_relapse(e$label)), trees)
U<-do.call(rbind,lapply(keep_units,unit_vals))
U$Cohort<-disp(U$cohort)

# ---- z-score (reference = developmental + GCT) -> score per method -----------
REF<-U$cohort %in% c("coorens_organ","coorens_panbody","oliver")
z<-function(col){ mu<-mean(U[[col]][REF],na.rm=TRUE); sdv<-sd(U[[col]][REF],na.rm=TRUE); (U[[col]]-mu)/ifelse(sdv==0,1,sdv) }
Z<-data.frame(z_tf=z("tf"), z_g=z("gamma"), z_i1=z("i1"), z_i2=z("i2"), z_i3=z("i3"))
U$scoreM1<-rowMeans(cbind(Z$z_tf,Z$z_g,Z$z_i1),na.rm=TRUE)
U$scoreM2<-rowMeans(cbind(Z$z_tf,Z$z_g,Z$z_i2),na.rm=TRUE)
U$scoreM3<-rowMeans(cbind(Z$z_tf,Z$z_g,Z$z_i3),na.rm=TRUE)

# ---- assemble long ----------------------------------------------------------
# The three methods only change the internal/terminal ratio (and the score
# through it). gamma and trunk fraction are method-invariant, so they are shown
# ONCE - a "trunk removed" trunk-fraction panel would be meaningless.
mk3<-function(metric,m1,m2,m3) rbind(
  data.frame(metric=metric, method="Current",                  value=U[[m1]], Cohort=U$Cohort),
  data.frame(metric=metric, method="Outgroup removed",         value=U[[m2]], Cohort=U$Cohort),
  data.frame(metric=metric, method="Outgroup + trunk removed", value=U[[m3]], Cohort=U$Cohort))
mk1<-function(metric,m) data.frame(metric=metric, method="Method-invariant", value=U[[m]], Cohort=U$Cohort)
L<-rbind(
  mk3("Cancer-likeness score","scoreM1","scoreM2","scoreM3"),
  mk3("Internal/terminal ratio","i1","i2","i3"),
  mk1("Pybus-Harvey gamma","gamma"),
  mk1("Trunk fraction","tf"))
L$panel <- ifelse(L$method=="Method-invariant",
                  paste0(L$metric, "\n(method-invariant)"),
                  paste(L$metric, L$method, sep="\n"))
L$panel <- factor(L$panel, levels=c(
  paste("Cancer-likeness score",     c("Current","Outgroup removed","Outgroup + trunk removed"), sep="\n"),
  paste("Internal/terminal ratio",   c("Current","Outgroup removed","Outgroup + trunk removed"), sep="\n"),
  "Pybus-Harvey gamma\n(method-invariant)", "Trunk fraction\n(method-invariant)"))

star<-function(p) cut(p,c(-Inf,.001,.01,.05,Inf),c("***","**","*","ns"))
# per-panel KW + BH pairwise Wilcoxon brackets
kw_tab<-list(); brk<-list()
for(pn in levels(L$panel)){
  d<-L[L$panel==pn & is.finite(L$value),]; if(!nrow(d)) next
  g<-factor(as.character(d$Cohort),levels=COH)
  kw<-kruskal.test(d$value~g)$p.value
  kw_tab[[pn]]<-data.frame(panel=pn, metric=d$metric[1], method=d$method[1], kw_p=kw)
  pw<-suppressWarnings(pairwise.wilcox.test(d$value,g,p.adjust.method="BH")$p.value)
  tb<-as.data.frame(as.table(pw)); names(tb)<-c("g1","g2","p"); tb<-tb[!is.na(tb$p)&tb$p<0.05,,drop=FALSE]
  rng<-range(d$value,na.rm=TRUE); span<-diff(rng); if(!is.finite(span)||span==0) span<-1
  xp<-setNames(seq_along(COH),COH)
  if(nrow(tb)){ tb$x<-xp[as.character(tb$g1)]; tb$xend<-xp[as.character(tb$g2)]
    tb<-tb[order(abs(tb$xend-tb$x)),]; tb$step<-seq_len(nrow(tb))
    tb$y<-rng[2]+0.10*span*tb$step; tb$xmid<-(tb$x+tb$xend)/2; tb$lab<-as.character(star(tb$p))
    tb$panel<-pn; brk[[pn]]<-tb }
}
KW<-do.call(rbind,kw_tab); BRK<-if(length(brk)) do.call(rbind,brk) else NULL
write.csv(U[,c("label","Cohort","tf","gamma","i1","i2","i3","scoreM1","scoreM2","scoreM3")],
          file.path(OUTDIR,"metric_values_by_unit.csv"), row.names=FALSE)
write.csv(KW[,c("metric","method","kw_p")], file.path(OUTDIR,"kruskal_wallis_by_panel.csv"), row.names=FALSE)
cat("== Kruskal-Wallis p by panel ==\n"); print(KW[,c("metric","method","kw_p")], row.names=FALSE)

# ---- figure -----------------------------------------------------------------
PAL<-c(Developmental="#2C7FB8", Teratoma="#D95F0E", "Malignant GCT"="#636363")
p<-ggplot(L, aes(Cohort, value, fill=Cohort)) +
  geom_boxplot(outlier.shape=NA, width=.62, alpha=.4) +
  geom_jitter(shape=21, width=.12, size=1.1, alpha=.8, colour="grey25") +
  facet_wrap(~panel, scales="free_y", ncol=3) +
  scale_fill_manual(values=PAL, guide="none") +
  scale_x_discrete(labels=function(x) sub("^Malignant GCT$","Malignant\nGCT",sub("^Developmental$","Dev",x))) +
  scale_y_continuous(expand=expansion(mult=c(0.05,0.22))) +
  labs(x=NULL, y=NULL) +
  theme(strip.text=element_text(size=10.5, face="bold"), axis.text.x=element_text(size=10))
if(!is.null(BRK)) p<-p +
  geom_segment(data=BRK, aes(x=x,xend=xend,y=y,yend=y), inherit.aes=FALSE, linewidth=0.4, colour="grey20") +
  geom_text(data=BRK, aes(x=xmid,y=y,label=lab), inherit.aes=FALSE, vjust=-0.1, size=3.6, fontface="bold")
ggsave(file.path(OUTDIR,"metric_method_comparison.pdf"), p, width=11, height=9.5,
       device=if(isTRUE(capabilities("cairo"))) cairo_pdf else grDevices::pdf, bg="white")
cat("\nwrote figure + tables to", OUTDIR, "\n")
