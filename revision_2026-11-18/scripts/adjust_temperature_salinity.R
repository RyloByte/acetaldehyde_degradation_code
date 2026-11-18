# Run from Clark root. Existing 16-Nov results remain unchanged.
set.seed(555);out<-'revision_2026-11-18/outputs';fig<-'revision_2026-11-18/figures'
rd<-function(f)read.delim(file.path(out,f),check.names=FALSE)
w<-function(x,f)write.table(x,file.path(out,f),sep='\t',quote=FALSE,row.names=FALSE,na='NA')
m<-rd('Table_S5_matched_samples_with_ancillary.tsv');m<-m[order(m$Date,m$Site),];m$Site<-factor(m$Site);m$Season<-factor(m$Season)
e<-rd('environmental_bacterial_counts.tsv');rownames(e)<-e$ASV;e<-as.matrix(e[,-1]);r<-sweep(e,2,colSums(e),'/');r<-r[,m$SampleID];pc<-min(r[r>0])/2;z<-log(r+pc);Xall<-t(sweep(z,2,colMeans(z),'-'))
old<-rd('Table_S6_site_season_reference.tsv');old<-old[match(colnames(Xall),old$ASV),];stopifnot(nrow(m)==62,ncol(Xall)==888,all(old$ASV==colnames(Xall)))
# Fixed CLR composition and pseudocount across models; no repeated feature selection.
models<-list(primary=list(form=~Site+Temperature_C+Salinity,idx=which(complete.cases(m[,c('Temperature_C','Salinity')]))),temperature_all62=list(form=~Site+Temperature_C,idx=1:nrow(m)),temperature_same61=list(form=~Site+Temperature_C,idx=which(!is.na(m$Salinity))),season_extended=list(form=~Site+Season+Temperature_C+Salinity,idx=which(!is.na(m$Salinity))))
summaries<-list();results<-list();designs<-list()
perm_unadjusted<-function(xr,yr){set.seed(555);xn<-scale(xr);count<-numeric(ncol(xr));rho<-as.vector(cor(xr,yr));for(k in 1:50){yp<-scale(replicate(1000,sample(yr)));p<-crossprod(xn,yp)/(length(yr)-1);count<-count+rowSums(abs(p)>=abs(rho)-1e-12)};(1+count)/50001}
p61<-NULL
for(nm in names(models)){
 cat('Starting',nm,'\n');flush.console();spec<-models[[nm]];d<-m[spec$idx,];X<-Xall[spec$idx,];y<-d$Acet_Deg;n<-length(y);Z<-model.matrix(spec$form,d);Q<-qr(Z);stopifnot(Q$rank==ncol(Z),all(colSums(e[,d$SampleID])>0))
 xr<-apply(X,2,rank);yr<-rank(y);Yres<-qr.resid(Q,yr);Xres<-qr.resid(Q,xr);rho<-as.vector(cor(xr,yr));partial<-as.vector(cor(Xres,Yres));df<-n-Q$rank-1
 if(n==62){stopifnot(max(abs(rho-old$rho_unadjusted))<1e-12);p0<-old$p_perm}else{if(is.null(p61))p61<-perm_unadjusted(xr,yr);p0<-p61}
 groups<-split(seq_len(n),d$Site);comb<-expand.grid(lapply(groups,function(ii)0:(length(ii)-1)));Yperm<-matrix(NA_real_,n,nrow(comb))
 for(k in seq_len(nrow(comb))){ix<-seq_len(n);for(g in seq_along(groups)){ii<-groups[[g]];ix[ii]<-ii[(seq_along(ii)-1+comb[k,g])%%length(ii)+1]};Yperm[,k]<-Yres[ix]}
 Yperm<-qr.resid(Q,Yperm);Xn<-sweep(Xres,2,sqrt(colSums(Xres^2)),'/');Yn<-sweep(Yperm,2,sqrt(colSums(Yperm^2)),'/');rp<-crossprod(Xn,Yn);pcyc<-rowMeans(abs(rp)>=abs(partial)-1e-12);rm(rp,Yperm)
 set.seed(555);boot<-matrix(NA_real_,ncol(X),2000)
 for(k in 1:2000){ix<-unlist(lapply(groups,function(ii){L<-length(ii);st<-sample.int(L,ceiling(L/3),replace=T);ii[head(unlist(lapply(st,function(s)(s-1+0:2)%%L+1)),L)]}));qb<-qr(Z[ix,,drop=F]);if(qb$rank<ncol(Z))next;yb<-qr.resid(qb,rank(y[ix]));xb<-qr.resid(qb,apply(X[ix,,drop=F],2,rank));boot[,k]<-suppressWarnings(as.vector(cor(xb,yb)))}
 ci<-t(apply(boot,1,quantile,c(.025,.975),na.rm=T));cand<-old$historical_incubation_candidate;ptval<-2*pt(-abs(partial*sqrt(df/(1-partial^2))),df)
 a<-data.frame(ASV=colnames(X),n=n,rho_unadjusted=rho,p_perm=p0,BH_unadjusted=p.adjust(p0,'BH'),partial_rho=partial,partial_t_p=ptval,BH_partial_t=p.adjust(ptval,'BH'),p_cyclic=pcyc,BH_cyclic=p.adjust(pcyc,'BH'),block_CI_low=ci[,1],block_CI_high=ci[,2],n_boot_valid=rowSums(is.finite(boot)),historical_incubation_candidate=cand)
 a$BH_candidate_cyclic<-NA;a$BH_candidate_cyclic[cand]<-p.adjust(pcyc[cand],'BH');a$BH_candidate_unadjusted<-NA;a$BH_candidate_unadjusted[cand]<-p.adjust(p0[cand],'BH');taxcols<-c('domain','phylum','class','order','family','genus','species');a<-cbind(a,old[,intersect(taxcols,colnames(old)),drop=F]);results[[nm]]<-a;w(a,paste0('temperature_salinity_',nm,'.tsv'))
 vif<-sapply(2:ncol(Z),function(j)1/(1-summary(lm(Z[,j]~Z[,-c(1,j),drop=F]))$r.squared))
 summaries[[nm]]<-data.frame(model=nm,n=n,nuisance_formula=paste(deparse(spec$form),collapse=''),nuisance_rank=Q$rank,ASV_model_residual_df=df,cyclic_combinations=nrow(comb),bootstrap_valid_min=min(a$n_boot_valid),bootstrap_valid_max=max(a$n_boot_valid),min_VIF=min(vif),max_VIF=max(vif),positive_unadjusted_BH=sum(rho>0&a$BH_unadjusted<.05),positive_adjusted_BH=sum(partial>0&a$BH_cyclic<.05),negative_adjusted_BH=sum(partial<0&a$BH_cyclic<.05),positive_candidate_BH=sum(partial[cand]>0&a$BH_candidate_cyclic[cand]<.05))
 designs[[nm]]<-data.frame(SampleID=d$SampleID,Z,check.names=F);w(designs[[nm]],paste0('design_',nm,'.tsv'))
 w(do.call(rbind,lapply(groups,function(ii)data.frame(Site=as.character(d$Site[ii[1]]),n=length(ii),min_gap_days=min(diff(as.Date(d$Date[ii]))),max_gap_days=max(diff(as.Date(d$Date[ii]))),residual_lag1=cor(head(Yres[ii],-1),tail(Yres[ii],-1))))),paste0('temporal_diagnostics_',nm,'.tsv'))
 print(summaries[[nm]]);print(a[a$ASV=='sq11',1:16]);flush.console()
}
w(results$primary,'Table_S6_environmental_associations.tsv');w(do.call(rbind,summaries),'Table_S7_adjustment_model_summary.tsv')
# Long comparison table keeps model-specific uncertainty and multiplicity families explicit.
w(do.call(rbind,lapply(names(results),function(nm)cbind(model=nm,results[[nm]]))),'Table_S7_adjustment_model_comparison.tsv')
saveRDS(list(metadata=m,CLR=Xall,pseudocount=pc,models=models,designs=designs,results=results),file.path(out,'temperature_salinity_analysis.rds'))
# Selection for Figure S3 is frozen to the prior 62-sample unadjusted screen.
plotfile<-function(name,fun){pdf(file.path(fig,paste0(name,'.pdf')),10,7);fun();dev.off();png(file.path(fig,paste0(name,'.png')),width=10,height=7,units='in',res=180);fun();dev.off()}
a<-results$primary
for(which in c('S3','S5')){
 ii<-if(which=='S3')head(order(old$BH_unadjusted,-old$rho_unadjusted),20)else which(a$historical_incubation_candidate)
 if(which=='S5')ii<-ii[order(a$partial_rho[ii],decreasing=T)]
 plotfile(paste0('Figure_',which,if(which=='S3')'_environmental_sensitivity'else '_candidate_sensitivity'),function(){par(mar=c(5,11,2,1));yy<-rev(seq_along(ii));plot(a$partial_rho[ii],yy,xlim=c(-1,1),yaxt='n',ylab='',xlab='Rank association adjusted for site, temperature and salinity',pch=19,main='61 complete samples; pointwise 95% block-bootstrap intervals',cex.main=.85);segments(a$block_CI_low[ii],yy,a$block_CI_high[ii],yy);axis(2,at=yy,labels=paste(ifelse(is.na(a$order[ii]),'Unassigned order',a$order[ii]),a$ASV[ii]),las=2,cex.axis=.75);abline(v=0,lty=2)})
}
capture.output(sessionInfo(),file=file.path(out,'temperature_salinity_sessionInfo.txt'))
