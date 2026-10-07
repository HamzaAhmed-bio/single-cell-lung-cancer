# Post-hoc robustness check prompted by observed donor heterogeneity and QC variation.
root <- normalizePath(file.path(dirname(sub('^--file=', '', grep('^--file=', commandArgs(), value=TRUE)[1])), '..'), winslash='/', mustWork=TRUE)
suppressPackageStartupMessages({library(edgeR);library(data.table)})
pb<-fread(file.path(root,'results/myeloid_pseudobulk_counts.csv.gz'),data.table=FALSE)
genes<-pb$gene;pb$gene<-NULL;pb<-as.matrix(pb);rownames(pb)<-genes
sm<-fread(file.path(root,'results/pseudobulk_samples.csv'),data.table=FALSE)
primary<-fread(file.path(root,'results/myeloid_pseudobulk_DE.csv'))
results<-list()
for(d in sort(unique(sm$donor_id))){
  s<-sm[sm$donor_id!=d,];s$condition<-factor(s$condition,levels=c('nLung','tLung'));s$donor_id<-factor(s$donor_id)
  design<-model.matrix(~donor_id+condition,s)
  y<-DGEList(pb[,s$Sample]);y<-y[filterByExpr(y,design),,keep.lib.sizes=FALSE];y<-calcNormFactors(y)
  y<-estimateDisp(y,design,robust=TRUE);fit<-glmQLFit(y,design,robust=TRUE)
  de<-topTags(glmQLFTest(fit,coef=ncol(design)),n=Inf)$table;de$gene<-rownames(de)
  joined<-merge(primary,de,by='gene',suffixes=c('_primary','_loo'))
  strong<-joined$FDR_primary<.05 & abs(joined$logFC_primary)>=1
  results[[d]]<-data.table(excluded_donor=d,pairs=nrow(s)/2,shared_genes=nrow(joined),logFC_spearman=cor(joined$logFC_primary,joined$logFC_loo,method='spearman'),primary_strong_genes_shared=sum(strong),strong_direction_agreement=mean(sign(joined$logFC_primary[strong])==sign(joined$logFC_loo[strong])),genes_FDR05=sum(de$FDR<.05))
  message('Leave-one-donor-out complete: ',d)
}
fwrite(rbindlist(results),file.path(root,'results/leave_one_donor_out.csv'))
