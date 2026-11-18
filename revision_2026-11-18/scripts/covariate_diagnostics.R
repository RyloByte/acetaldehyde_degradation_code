out<-'revision_2026-11-18/outputs'
m<-read.delim(file.path(out,'Table_S5_matched_samples.tsv'));a<-read.delim(file.path(out,'ancillary_verified.tsv'));m<-merge(m,a,by=c('SampleID','Sample_Num','Date','Site'),sort=FALSE);m$Site<-factor(m$Site);m$Season<-factor(m$Season)
write.table(m,file.path(out,'Table_S5_matched_samples_with_ancillary.tsv'),sep='\t',quote=F,row.names=F,na='NA')
print(cor(m[,c('Acet_Deg','Temperature_C','Salinity')],method='spearman',use='pairwise.complete.obs'))
forms<-list(site_temperature=~Site+Temperature_C,site_temperature_salinity=~Site+Temperature_C+Salinity,site_season_temperature_salinity=~Site+Season+Temperature_C+Salinity)
res<-list()
for(nm in names(forms)){
 Z<-model.matrix(forms[[nm]],m);vv<-sapply(2:ncol(Z),function(j)1/(1-summary(lm(Z[,j]~Z[,-c(1,j),drop=F]))$r.squared));r<-data.frame(model=nm,n=nrow(Z),rank=qr(Z)$rank,term=colnames(Z)[-1],VIF=vv);print(r);res[[nm]]<-r
}
write.table(do.call(rbind,res),file.path(out,'temperature_salinity_covariate_diagnostics.tsv'),sep='\t',quote=F,row.names=F)
print(aggregate(cbind(Temperature_C,Salinity)~Site,m,range));print(aggregate(Temperature_C~Season,m,range))
