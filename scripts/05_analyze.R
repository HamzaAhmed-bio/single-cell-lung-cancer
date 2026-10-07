root <- normalizePath(file.path(dirname(sub('^--file=', '', grep('^--file=', commandArgs(), value=TRUE)[1])), '..'), winslash='/', mustWork=TRUE)
suppressPackageStartupMessages({library(Seurat);library(Matrix);library(data.table);library(ggplot2);library(edgeR);library(jsonlite)})
set.seed(42)
counts <- readRDS(file.path(root,'data/paired_counts.rds'))
meta <- fread(file.path(root,'results/cell_qc.csv.gz'),data.table=FALSE)
stopifnot(identical(meta$Index,colnames(counts)))
# Primary analysis preserves author-filtered cells satisfying the published basic bounds.
meta$keep <- meta$nFeature_RNA>=200 & meta$nFeature_RNA<=10000 & meta$nCount_RNA>=100 & meta$nCount_RNA<=150000 & meta$percent_mt<=20
fwrite(meta,file.path(root,'results/cell_manifest.csv.gz'))
fwrite(as.data.table(meta)[,.(before=.N,retained=sum(keep)),by=.(Sample,donor_id,condition)],file.path(root,'results/retention.csv'))
counts <- counts[,meta$keep]; meta <- meta[meta$keep,]; rownames(meta)<-meta$Index
stopifnot(all(table(meta$Sample)>100))
save_plot <- function(p,name,w=10,h=7) ggsave(file.path(root,'figures',paste0(name,'.png')),p,width=w,height=h,dpi=170)

# All retained cells, not the embedding subset, supply denominators.
composition <- as.data.table(meta)[,.N,by=.(Sample,donor_id,condition,Cell_type)]
grid <- CJ(Sample=unique(meta$Sample),Cell_type=sort(unique(meta$Cell_type)))
composition <- merge(grid,composition,by=c('Sample','Cell_type'),all.x=TRUE)
composition[is.na(N),N:=0L]
lookup <- unique(as.data.table(meta)[,.(Sample,donor_id,condition)])
composition[,c('donor_id','condition'):=NULL]
composition <- merge(composition,lookup,by='Sample')
composition[,fraction:=N/sum(N),by=Sample]
fwrite(composition,file.path(root,'results/cell_composition.csv'))
save_plot(ggplot(composition,aes(Sample,fraction,fill=Cell_type))+geom_col()+facet_grid(~condition,scales='free_x',space='free_x')+theme_bw()+theme(axis.text.x=element_text(angle=65,hjust=1))+labs(title='Captured cell composition by paired sample',x=NULL,y='Fraction of retained cells',fill='Published label'),'02_composition',13,7)
immune <- c('T lymphocytes','B lymphocytes','NK cells','Myeloid cells','MAST cells')
ic <- composition[Cell_type %in% immune]
ic[,immune_fraction:=N/sum(N),by=Sample]
tests <- rbindlist(lapply(immune,function(label){
  wide <- dcast(ic[Cell_type==label],donor_id~condition,value.var='immune_fraction')
  stopifnot(!anyNA(wide),nrow(wide)>=6)
  d <- wide$tLung-wide$nLung
  signs <- as.matrix(expand.grid(rep(list(c(-1,1)),length(d))))
  p <- mean(abs(drop(signs%*%d)/length(d))>=abs(mean(d))-1e-12)
  data.table(cell_type=label,donor_pairs=length(d),mean_difference=mean(d),p_value=p)
}))
tests[,FDR:=p.adjust(p_value,'BH')]
fwrite(tests,file.path(root,'results/immune_composition_tests.csv'))
save_plot(ggplot(ic,aes(condition,immune_fraction,group=donor_id))+geom_line(alpha=.5,color='#59718c')+geom_point(aes(color=condition),size=2)+facet_wrap(~Cell_type,scales='free_y')+theme_bw()+labs(title='Paired immune composition',y='Fraction among five immune lineages',x=NULL),'03_paired_immune',11,7)

# Paired raw-count pseudobulk, aggregated within the published myeloid compartment.
my <- meta[meta$Cell_type=='Myeloid cells',]
sizes <- table(my$Sample)
eligible <- names(sizes)[sizes>=30]
sm <- as.data.frame(lookup[Sample %in% eligible]); good <- names(which(table(sm$donor_id)==2))
sm <- sm[sm$donor_id %in% good,];sm<-sm[order(sm$donor_id,sm$condition),]
stopifnot(length(good)>=6)
pb <- sapply(sm$Sample,function(s) Matrix::rowSums(counts[,meta$Sample==s & meta$Cell_type=='Myeloid cells',drop=FALSE]))
rownames(pb)<-rownames(counts); colnames(pb)<-sm$Sample
sm$condition<-factor(sm$condition,levels=c('nLung','tLung'));sm$donor_id<-factor(sm$donor_id)
design <- model.matrix(~donor_id+condition,sm)
stopifnot(qr(design)$rank==ncol(design))
y<-DGEList(pb); keep<-filterByExpr(y,design);y<-y[keep,,keep.lib.sizes=FALSE];y<-calcNormFactors(y)
y<-estimateDisp(y,design,robust=TRUE);fit<-glmQLFit(y,design,robust=TRUE);test<-glmQLFTest(fit,coef=ncol(design))
de<-topTags(test,n=Inf)$table;de$gene<-rownames(de)
fwrite(de,file.path(root,'results/myeloid_pseudobulk_DE.csv'))
fwrite(data.table(gene=rownames(pb),pb),file.path(root,'results/myeloid_pseudobulk_counts.csv.gz'))
fwrite(cbind(sm,cell_count=as.integer(sizes[sm$Sample]),library_size=y$samples$lib.size,norm_factor=y$samples$norm.factors),file.path(root,'results/pseudobulk_samples.csv'))
source(file.path(root,'scripts/plot_mds.R'));plot_pseudobulk_mds(y,sm,root)
png(file.path(root,'figures/05_dispersion.png'),width=1300,height=1000,res=150);plotBCV(y);dev.off()
de$significant<-de$FDR<.05 & abs(de$logFC)>=1
save_plot(ggplot(de,aes(logFC,-log10(pmax(FDR,1e-300)),color=significant))+geom_point(alpha=.6,size=.8)+scale_color_manual(values=c('#adb7c4','#b54c45'))+theme_bw()+labs(title='Myeloid expression: tumor versus matched non-tumor lung',x='log2 fold change (tumor / non-tumor)',y='-log10 BH FDR',color='FDR < .05 & |logFC| >= 1'),'06_myeloid_volcano')
saveRDS(list(y=y,design=design,fit=fit,test=test),file.path(root,'results/pseudobulk_model.rds'))

# The embedding uses an explicitly recorded sample-balanced subset.
selected <- unlist(lapply(split(meta$Index,meta$Sample),function(ids) sample(ids,min(1500,length(ids)))),use.names=FALSE)
fwrite(data.table(cell_id=selected),file.path(root,'metadata/embedding_cells.csv'))
obj<-CreateSeuratObject(counts[,selected],meta.data=meta[selected,],min.cells=0,min.features=0)
obj<-NormalizeData(obj,verbose=FALSE)
obj<-FindVariableFeatures(obj,nfeatures=2000,verbose=FALSE)
obj<-ScaleData(obj,features=VariableFeatures(obj),verbose=FALSE)
obj<-RunPCA(obj,npcs=30,seed.use=42,verbose=FALSE)
save_plot(ElbowPlot(obj,ndims=30)+ggtitle('PCA variance profile; 30 PCs used for exploration'),'07_pca_elbow')
obj<-FindNeighbors(obj,dims=1:30,verbose=FALSE)
obj<-FindClusters(obj,resolution=c(.3,.5,.8),random.seed=42,verbose=FALSE)
obj$seurat_clusters<-obj$RNA_snn_res.0.5;Idents(obj)<-'seurat_clusters'
obj<-RunUMAP(obj,dims=1:30,seed.use=42,verbose=FALSE)
save_plot(DimPlot(obj,group.by='Cell_type',raster=FALSE,pt.size=.1)+ggtitle('Published cell labels on a new Seurat UMAP'),'08_umap_labels',13,8)
save_plot(DimPlot(obj,group.by='seurat_clusters',label=TRUE,raster=FALSE,pt.size=.1)+ggtitle('Unsupervised Seurat clusters (resolution 0.5)'),'09_umap_clusters')
save_plot(DimPlot(obj,group.by='condition',split.by='condition',raster=FALSE,pt.size=.1)+ggtitle('Tumor and non-tumor cells on the shared UMAP'),'10_umap_condition',13,6)
save_plot(DimPlot(obj,group.by='donor_id',raster=FALSE,pt.size=.1)+ggtitle('Donor structure: inspect alongside cell identities'),'11_umap_donors',11,7)
markers<-intersect(c('CD3D','CD3E','MS4A1','CD79A','NKG7','GNLY','LYZ','LST1','FCGR3A','TPSAB1','KIT','EPCAM','KRT19','COL1A1','DCN','PECAM1','VWF'),rownames(obj))
save_plot(DotPlot(obj,features=markers,group.by='Cell_type')+RotatedAxis()+ggtitle('Canonical marker review of published labels'),'12_markers',13,6)
emb<-as.data.frame(Embeddings(obj,'umap'));emb$cell_id<-rownames(emb)
fwrite(merge(emb,obj[[]],by.x='cell_id',by.y='Index'),file.path(root,'results/embedding_metadata.csv.gz'))
fwrite(as.data.table(table(obj$seurat_clusters,obj$Cell_type)),file.path(root,'results/cluster_label_counts.csv'))
saveRDS(obj,file.path(root,'results/seurat_embedding.rds'))
write_json(list(retained_cells=nrow(meta),embedding_cells=length(selected),donor_pairs=length(good),genes_tested=nrow(de),genes_FDR05=sum(de$FDR<.05),genes_FDR05_logFC1=sum(de$significant),clusters=length(unique(obj$seurat_clusters))),file.path(root,'results/analysis_summary.json'),auto_unbox=TRUE,pretty=TRUE)
writeLines(capture.output(sessionInfo()),file.path(root,'results/sessionInfo.txt'))
print('Core analysis complete')
