set.seed(555)
source('revision_2026-11-16/scripts/extra_figures.R')
ar<-rd('Table_S3_incubation_ASV.tsv');fr<-rd('Table_S4_incubation_family.tsv');hist<-rd('historical_limma_reproduced.tsv');sel<-match(hist$ASV[hist$BH<.05&hist$slope>0],ar$ID);sel<-sel[order(ar$WT[sel],decreasing=T)]
save('Figure_10_descriptive_CLR',function(){par(mar=c(5,15,1,1));v<-ar$delta_CLR_log2_T3[sel];yy<-rev(seq_along(sel));plot(v,yy,xlim=range(c(0,v)),yaxt='n',ylab='',xlab='Change in CLR / ln(2), T3 versus WT',pch=ifelse(ar$Class[sel]=='Sustained',19,1),col='#8b2222');segments(0,yy,v,yy,col='#8b2222');axis(2,at=yy,labels=ar$Label[sel],las=2,cex.axis=.8);abline(v=c(0,1),lty=c(1,3),col='gray');legend('topright',c('Sustained','Bloom'),pch=c(19,1),col='#8b2222',bty='n')},11,7)
save('Figure_9_descriptive_trajectories',function(){par(mfrow=c(4,4),mar=c(4,4,2,1),mgp=c(2.2,.6,0));for(j in sel)plot(c(0,1,2,5),100*as.numeric(ar[j,c('WT','T1','T2','T3')]),type='b',pch=19,xlab='Reported day',ylab='Relative abundance (%)',main=ar$Label[j],cex.main=.7)},12,10)
top<-head(order(apply(fr[,c('WT','T1','T2','T3')],1,max),decreasing=T),12)
save('Figure_S6_family_trajectories',function(){par(mfrow=c(4,3),mar=c(4,4,2,1),mgp=c(2.2,.6,0));for(j in top){label<-if(grepl('PeM15',fr$Label[j]))'Unassigned family (PeM15)'else fr$Label[j];plot(c(0,1,2,5),100*as.numeric(fr[j,c('WT','T1','T2','T3')]),type='b',pch=19,xlab='Reported day',ylab='Relative abundance (%)',main=label,cex.main=.75)}},12,10)
# Sensitivity around each matrix's actual half-minimum pseudocount.
b<-as.matrix(rd('incubation_bacterial_counts.tsv')[,-1]);rownames(b)<-ar$ID;membership<-rd('family_membership.tsv');f<-rowsum(b,membership$family_key,reorder=F);res<-list()
for(rank in c('ASV','family')){x<-if(rank=='ASV')b else f;basepc<-min(x[x>0])/2;for(mult in c(.5,1,2)){z<-log(x+basepc*mult);z<-sweep(z,2,colMeans(z),'-');d<-sweep(z,1,z[,1],'-')/log(2);res[[paste(rank,mult)]]<-data.frame(rank=rank,ID=rownames(x),pseudocount=basepc*mult,delta_CLR_log2_T3=d[,4],Class=ifelse(d[,2]<=d[,3]&d[,3]<=d[,4]&d[,4]>=1,'Sustained',ifelse(apply(d[,2:4],1,max)>=1,'Bloom','None')))}}
write.table(do.call(rbind,res),file.path(out,'pseudocount_sensitivity_main.tsv'),sep='\t',quote=F,row.names=F)
# Keep the legend inside its own panel, avoiding clipping at Word figure widths.
for(name in c('Figure_5_environmental_phyla','Figure_7_incubation_phyla','Figure_8_incubation_orders')){
 dat<-rd(paste0(name,'.tsv'));rr<-as.matrix(dat[,-c(1,2)]);rownames(rr)<-dat$Taxon;top<-head(order(rowMeans(rr),decreasing=T),10);mat<-rr[top,,drop=F];if(length(top)<nrow(rr))mat<-rbind(mat,Other=colSums(rr[-top,,drop=F]));if(ncol(mat)==4)colnames(mat)<-c('WT','T1','T2','T3')
 if(grepl('phyla',name)){allphy<-sort(unique(c(rd('Figure_5_environmental_phyla.tsv')$Taxon,rd('Figure_7_incubation_phyla.tsv')$Taxon)));cm<-setNames(hcl.colors(length(allphy),'Dark 3'),allphy);cols<-cm[rownames(mat)];cols[is.na(cols)]<-'gray80';names(cols)<-rownames(mat)}else cols<-setNames(hcl.colors(nrow(mat),'Spectral'),rownames(mat))
 long<-as.data.frame(as.table(mat));names(long)<-c('Taxon','Sample','Abundance');long$Taxon<-factor(long$Taxon,levels=rownames(mat))
 gp<-ggplot2::ggplot(long,ggplot2::aes(x=Sample,y=Abundance,fill=Taxon))+ggplot2::geom_col(width=.9)+ggplot2::scale_fill_manual(values=cols)+ggplot2::scale_y_continuous(expand=c(0,0))+ggplot2::coord_cartesian(ylim=c(0,1))+ggplot2::theme_minimal(base_size=11)+ggplot2::theme(axis.text.x=ggplot2::element_text(angle=90,hjust=1,vjust=.5,size=if(ncol(mat)>10)5 else 11),panel.grid.minor=ggplot2::element_blank())+ggplot2::labs(y='Relative abundance',x=NULL,fill=NULL)
 save(name,function()print(gp),12,6)
}
