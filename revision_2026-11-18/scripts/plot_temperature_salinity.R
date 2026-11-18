out<-'revision_2026-11-18/outputs';fig<-'revision_2026-11-18/figures'
audit<-readRDS(file.path(out,'temperature_salinity_analysis.rds'));results<-audit$results;old<-read.delim(file.path(out,'Table_S6_site_season_reference.tsv'));old<-old[match(colnames(audit$CLR),old$ASV),]
# Selection for Figure S3 is frozen to the prior 62-sample unadjusted screen.
plotfile<-function(name,fun){pdf(file.path(fig,paste0(name,'.pdf')),10,7);fun();dev.off();png(file.path(fig,paste0(name,'.png')),width=10,height=7,units='in',res=180);fun();dev.off()}
a<-results$primary
for(which in c('S3','S5')){
 ii<-if(which=='S3')head(order(old$BH_unadjusted,-old$rho_unadjusted),20)else which(a$historical_incubation_candidate)
 if(which=='S5')ii<-ii[order(a$partial_rho[ii],decreasing=T)]
 plotfile(paste0('Figure_',which,if(which=='S3')'_environmental_sensitivity'else '_candidate_sensitivity'),function(){par(mar=c(5,11,2,1));yy<-rev(seq_along(ii));plot(a$partial_rho[ii],yy,xlim=c(-1,1),yaxt='n',ylab='',xlab='Rank association adjusted for site, temperature and salinity',pch=19,main='61 complete samples; pointwise 95% block-bootstrap intervals',cex.main=.85);segments(a$block_CI_low[ii],yy,a$block_CI_high[ii],yy);axis(2,at=yy,labels=paste(ifelse(is.na(a$order[ii]),'Unassigned order',a$order[ii]),a$ASV[ii]),las=2,cex.axis=.75);abline(v=0,lty=2)})
}
