root <- normalizePath(file.path(dirname(sub('^--file=', '', grep('^--file=', commandArgs(), value=TRUE)[1])), '..'), winslash='/', mustWork=TRUE)
args<-commandArgs(trailingOnly=TRUE)
worker_mode<-length(args)==2
suppressPackageStartupMessages({library(scDblFinder);library(SingleCellExperiment);library(BiocParallel);library(data.table);library(Matrix);library(edgeR);library(jsonlite)})
counts<-readRDS(file.path(root,'data/paired_counts.rds'))
meta<-fread(file.path(root,'results/cell_manifest.csv.gz'),data.table=FALSE)
stopifnot(identical(meta$Index,colnames(counts)))
calls<-list()
sample_order<-sort(unique(meta$Sample))
if(worker_mode) sample_order<-sample_order[(seq_along(sample_order)-1L) %% as.integer(args[2]) == as.integer(args[1])]
for(s in sample_order){
  dest<-file.path(root,'results',paste0('doublets_',s,'.csv'))
  if(file.exists(dest)){calls[[s]]<-fread(dest);next}
  idx<-which(meta$Sample==s & meta$keep)
  set.seed(42+match(s,sort(unique(meta$Sample))))
  sce<-SingleCellExperiment(list(counts=counts[,idx,drop=FALSE]))
  sce<-scDblFinder(sce,BPPARAM=SerialParam(),verbose=FALSE)
  calls[[s]]<-data.table(cell_id=colnames(sce),Sample=s,score=sce$scDblFinder.score,classification=sce$scDblFinder.class)
  fwrite(calls[[s]],paste0(dest,'.partial'))
  stopifnot(file.rename(paste0(dest,'.partial'),dest))
  message('Doublet assessment completed: ',s)
}
if(worker_mode) quit(save='no',status=0)
calls<-rbindlist(calls);fwrite(calls,file.path(root,'results/doublet_scores.csv.gz'))
fwrite(calls[,.(cells=.N,predicted_doublets=sum(classification=='doublet'),fraction=mean(classification=='doublet')),by=Sample],file.path(root,'results/doublet_summary.csv'))
meta$doublet<-calls$classification[match(meta$Index,calls$cell_id)]=='doublet'
use<-meta$keep & !is.na(meta$doublet) & !meta$doublet
meta<-meta[use,];counts<-counts[,use]
my<-meta[meta$Cell_type=='Myeloid cells',];sizes<-table(my$Sample)
sm<-unique(meta[meta$Sample %in% names(sizes)[sizes>=30],c('Sample','donor_id','condition')])
good<-names(which(table(sm$donor_id)==2));sm<-sm[sm$donor_id %in% good,];sm<-sm[order(sm$donor_id,sm$condition),]
stopifnot(length(good)>=6)
pb<-sapply(sm$Sample,function(s) Matrix::rowSums(counts[,meta$Sample==s & meta$Cell_type=='Myeloid cells',drop=FALSE]))
rownames(pb)<-rownames(counts)
sm$condition<-factor(sm$condition,levels=c('nLung','tLung'));sm$donor_id<-factor(sm$donor_id)
design<-model.matrix(~donor_id+condition,sm)
y<-DGEList(pb);y<-y[filterByExpr(y,design),,keep.lib.sizes=FALSE];y<-calcNormFactors(y);y<-estimateDisp(y,design,robust=TRUE)
fit<-glmQLFit(y,design,robust=TRUE);tt<-topTags(glmQLFTest(fit,coef=ncol(design)),n=Inf)$table;tt$gene<-rownames(tt)
fwrite(tt,file.path(root,'results/myeloid_DE_without_predicted_doublets.csv'))
primary<-fread(file.path(root,'results/myeloid_pseudobulk_DE.csv'))
joined<-merge(primary,tt,by='gene',suffixes=c('_primary','_sensitivity'))
write_json(list(cells_without_predicted_doublets=nrow(meta),donor_pairs=length(good),shared_genes=nrow(joined),logFC_spearman=cor(joined$logFC_primary,joined$logFC_sensitivity,method='spearman'),significant_both=sum(joined$FDR_primary<.05 & joined$FDR_sensitivity<.05)),file.path(root,'results/doublet_sensitivity_summary.json'),auto_unbox=TRUE,pretty=TRUE)
composition<-as.data.table(meta)[,.N,by=.(Sample,donor_id,condition,Cell_type)]
composition[,fraction:=N/sum(N),by=Sample]
fwrite(composition,file.path(root,'results/composition_without_predicted_doublets.csv'))
