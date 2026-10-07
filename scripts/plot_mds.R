plot_pseudobulk_mds <- function(y,sm,root){
  stopifnot(requireNamespace('edgeR',quietly=TRUE))
  coords<-limma::plotMDS(y,plot=FALSE)
  d<-data.frame(donor=sm$donor_id,condition=sm$condition,x=coords$x,y=coords$y)
  p<-ggplot2::ggplot(d,ggplot2::aes(x,y,color=condition))+
    ggplot2::geom_line(ggplot2::aes(group=donor),color='grey75',linewidth=.4)+
    ggplot2::geom_point(size=2.5)+
    ggrepel::geom_text_repel(ggplot2::aes(label=donor),seed=42,size=3.5,max.overlaps=Inf,show.legend=FALSE)+
    ggplot2::scale_color_manual(values=c(nLung='#3676a1',tLung='#b54c45'),labels=c('Non-tumor','Tumor'))+
    ggplot2::theme_bw(base_size=12)+
    ggplot2::labs(title='Myeloid pseudobulk relationships',subtitle='Lines connect matched samples from each donor',x='Leading logFC dimension 1',y='Leading logFC dimension 2',color=NULL)
  ggplot2::ggsave(file.path(root,'figures/04_pseudobulk_mds.png'),p,width=10,height=7,dpi=170)
}
