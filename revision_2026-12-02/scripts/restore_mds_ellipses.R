# Restore the original 80% t data ellipses using frozen ordination coordinates.
# Neither ordination coordinates nor statistical outputs are recalculated.
suppressPackageStartupMessages(library(ggplot2))
D <- 'revision_2026-12-02'
o <- read.delim('revision_2026-11-18/outputs/ordination.tsv')
o$Site <- factor(o$Site)
flow <- c(ebb='#d95f02',flood='#1b9e77')
season <- c(Spring='#66c2a5',Summer='#fc8d62',Fall='#8da0cb',Winter='#e78ac3')
site <- c('1'='#1b9e77','2'='#d95f02','3'='#7570b3')
for (g in c('Tide_Flow','Site','Season')) {
  z <- if(g=='Tide_Flow') o[o$Tide_Flow %in% c('ebb','flood'),] else o
  z$Group <- factor(z[[g]])
  pal <- switch(g,Tide_Flow=flow,Site=site,Season=season)
  p <- ggplot(z,aes(X1,X2,fill=Group,shape=Site))
  if (g=='Site') {
    p <- p+stat_ellipse(aes(x=X1,y=X2,group=Group,colour=Group,linetype=Group),
      inherit.aes=FALSE,type='t',level=.80,linewidth=1.1,show.legend=FALSE)+
      scale_linetype_manual(values=c('1'='solid','2'='dotted','3'='dashed'))
  } else {
    p <- p+stat_ellipse(aes(x=X1,y=X2,group=Group,colour=Group),
      inherit.aes=FALSE,type='t',level=.80,linewidth=1.1,show.legend=FALSE)
  }
  p <- p+geom_point(size=4,colour='black',stroke=.5)+
    scale_colour_manual(values=pal,guide='none')+
    scale_shape_manual(values=c('1'=21,'2'=22,'3'=23))+
    scale_fill_manual(values=pal,name=gsub('_',' ',g))+
    labs(x='MDS1',y='MDS2')+
    theme_minimal(base_size=22,base_family='Times New Roman')+
    theme(axis.title=element_text(face='bold'),axis.text=element_text(colour='black'),
      panel.grid=element_blank(),legend.title=element_text(face='bold'),
      legend.position='bottom',legend.box=if(g=='Season')'vertical' else 'horizontal',
      plot.margin=margin(12,16,12,12))+
    guides(fill=guide_legend(nrow=1,override.aes=if(g=='Site')list(size=4)else list(shape=21,size=4)))
  ggsave(file.path(D,'figures',paste0('Figure_6_',g,'.pdf')),p,width=9,height=7,device=cairo_pdf,bg='white')
  ggsave(file.path(D,'figures',paste0('Figure_6_',g,'.png')),p,width=9,height=7,dpi=240,bg='white')
  # Validate that there is precisely one ellipse per intended group, not per site×group.
  built <- ggplot_build(p)
  stopifnot(length(unique(built$data[[1]]$group))==length(unique(z$Group)))
  write.table(built$data[[1]],file.path(D,'audit',paste0('ellipse_',g,'.tsv')),sep='\t',row.names=FALSE)
}
