root <- normalizePath(file.path(dirname(sub('^--file=', '', grep('^--file=', commandArgs(), value=TRUE)[1])), '..'), winslash='/', mustWork=TRUE)
suppressPackageStartupMessages({library(fgsea);library(data.table);library(ggplot2);library(Seurat);library(Matrix)})
meta<-fread(file.path(root,'results/cell_manifest.csv.gz'))
sub<-meta[keep==TRUE & Cell_type=='Myeloid cells',.N,by=.(Sample,donor_id,condition,Cell_subtype)]
sub[,fraction:=N/sum(N),by=Sample]
fwrite(sub,file.path(root,'results/myeloid_subtype_composition.csv'))
p<-ggplot(sub,aes(Sample,fraction,fill=Cell_subtype))+geom_col()+facet_grid(~condition,scales='free_x',space='free_x')+theme_bw()+theme(axis.text.x=element_text(angle=65,hjust=1))+labs(title='Published myeloid subtypes: a source of mixture effects',x=NULL,y='Fraction of captured myeloid cells',fill='Published subtype')
ggsave(file.path(root,'figures/14_myeloid_subtypes.png'),p,width=13,height=7,dpi=170)
de<-fread(file.path(root,'results/myeloid_pseudobulk_DE.csv'))
pathways<-gmtPathways(file.path(root,'metadata/hallmark_2020.gmt'))
stats<-setNames(sign(de$logFC)*sqrt(de$F),de$gene)
stats<-sort(stats,decreasing=TRUE)
set.seed(42)
fg<-fgseaMultilevel(pathways=pathways,stats=stats,minSize=15,maxSize=500,nproc=1,eps=0)
fg<-fg[order(padj)];fg[,leadingEdge:=vapply(leadingEdge,paste,collapse=';',FUN.VALUE=character(1))]
fwrite(fg,file.path(root,'results/hallmark_enrichment.csv'))
top<-head(fg,15);top[,pathway:=factor(pathway,levels=rev(pathway))]
p<-ggplot(top,aes(NES,pathway,color=padj<.05,size=size))+geom_point()+geom_vline(xintercept=0,linetype=2)+theme_bw()+labs(title='Exploratory Hallmark enrichment in the myeloid compartment',x='Normalized enrichment score (positive: tumor)',y=NULL,color='BH FDR < .05',size='Tested genes')
ggsave(file.path(root,'figures/13_pathways.png'),p,width=12,height=8,dpi=170)
obj<-readRDS(file.path(root,'results/seurat_embedding.rds'))
original_genes<-readLines(file.path(root,'data/paired_counts/genes.tsv'))
stopifnot(length(original_genes)==nrow(obj))
fwrite(data.table(original_gene=original_genes,seurat_gene=rownames(obj)),file.path(root,'metadata/seurat_gene_name_mapping.csv'))
x<-GetAssayData(obj,layer='data'); groups<-as.character(obj$seurat_clusters)
descriptive<-rbindlist(lapply(sort(unique(groups)),function(g){
 in_group<-groups==g
 # Reverse log1p before calculating means; descriptive only, no cell-level P values.
 a<-Matrix::rowMeans(expm1(x[,in_group,drop=FALSE])); b<-Matrix::rowMeans(expm1(x[,!in_group,drop=FALSE]))
 pa<-Matrix::rowMeans(x[,in_group,drop=FALSE]>0);pb<-Matrix::rowMeans(x[,!in_group,drop=FALSE]>0)
 z<-data.table(cluster=g,gene=rownames(x),log2_mean_ratio=log2((a+1)/(b+1)),detected_in=pa,detected_out=pb)
 head(z[detected_in>=.25 & detected_in>detected_out][order(-log2_mean_ratio)],20)
}))
fwrite(descriptive,file.path(root,'results/descriptive_cluster_markers.csv'))
