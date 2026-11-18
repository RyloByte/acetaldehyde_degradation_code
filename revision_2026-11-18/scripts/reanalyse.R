# Run from Clark workspace root with the clark R environment. Originals never overwritten.
suppressPackageStartupMessages({library(phyloseq);library(vegan);library(picante);library(limma)})
set.seed(555); out <- 'revision_2026-11-18/outputs'; fig <- 'revision_2026-11-18/figures'
w<-function(x,f) write.table(x,file.path(out,f),sep='\t',quote=FALSE,row.names=FALSE,na='NA')
ps<-readRDS('results/phyloseq_dump/phyloseq_rebuilt.rds'); a<-as(otu_table(ps),'matrix');if(!taxa_are_rows(ps))a<-t(a)
tx<-as(tax_table(ps),'matrix');md<-as(sample_data(ps),'data.frame'); ids<-rownames(a)
org<-apply(tx,1,function(x)any(grepl('chloroplast|mitochond|plastid',x,ignore.case=T)))
bac<-!org & !is.na(tx[,'domain']) & tx[,'domain']=='Bacteria'
rule<-function(x) {r<-sweep(x,2,colSums(x),'/');rowSums(r>.0005)>=3|apply(r,1,max)>=.005}
clr<-function(x,pc=min(x[x>0])/2){z<-log(x+pc);sweep(z,2,colMeans(z),'-')}
season<-function(d) c('Winter','Winter','Spring','Spring','Spring','Summer','Summer','Summer','Fall','Fall','Fall','Winter')[as.integer(format(as.Date(d),'%m'))]
env<-setdiff(colnames(a),paste0('WA',5971:5985)); ke<-rule(a[,env]); inc<-c('WA5960','WA5974','WA5975','WA5976');ki<-rule(a[,inc]);
e<-a[ke&bac,env]; b<-a[ki&bac,inc]; er<-sweep(e,2,colSums(e),'/'); br<-sweep(b,2,colSums(b),'/')
w(data.frame(ASV=ids,environmental_abundance_rule=ke,incubation_abundance_rule=ki,bacterial_target=bac,organelle=org,tx),'filter_ledger.tsv')
w(data.frame(SampleID=colnames(a),original_reads=colSums(a),organelle_reads=colSums(a[org,]),unassigned_domain_reads=colSums(a[is.na(tx[,'domain']),])),'sample_depth_organelle.tsv')
w(data.frame(ASV=rownames(e),e),'environmental_bacterial_counts.tsv');w(data.frame(ASV=rownames(b),b),'incubation_bacterial_counts.tsv')
# Incubation: aggregate counts before response calculations; unknown families kept by complete parent lineage.
fam<-tx[rownames(b),'family']; unknown<-is.na(fam)|tolower(fam)%in%c('unclassified','uncultured','')
parent<-apply(tx[rownames(b),c('domain','phylum','class','order'),drop=F],1,function(v)paste(ifelse(is.na(v),'NA',v),collapse=';'))
fam[unknown]<-paste0('Unassigned family [',parent[unknown],']')
fkey<-paste(parent,fam,sep=';'); f<-rowsum(b,fkey,reorder=FALSE); flabel<-fam[match(rownames(f),fkey)]
response<-function(x,labels){r<-sweep(x,2,colSums(x),'/'); z<-clr(x);d<-sweep(z,1,z[,1],'-')/log(2);cl<-ifelse(d[,2]<=d[,3]&d[,3]<=d[,4]&d[,4]>=1,'Sustained',ifelse(apply(d[,2:4,drop=F],1,max)>=1,'Bloom','None')); data.frame(ID=rownames(x),Label=labels,baseline_reads=x[,1],baseline_zero=x[,1]==0,WT=r[,1],T1=r[,2],T2=r[,3],T3=r[,4],change_percentage_points=100*(r[,4]-r[,1]),relative_abundance_ratio_T3_WT=ifelse(r[,1]>0,r[,4]/r[,1],NA),delta_CLR_log2_T1=d[,2],delta_CLR_log2_T2=d[,3],delta_CLR_log2_T3=d[,4],Class=cl)}
lab<-apply(tx[rownames(b),c('genus','family','order','class','phylum'),drop=F],1,function(v)v[which(!is.na(v))[1]])
ar<-response(b,paste(lab,rownames(b)));ar$family<-fam;fr<-response(f,flabel)
w(ar,'Table_S3_incubation_ASV.tsv');w(fr,'Table_S4_incubation_family.tsv');w(data.frame(ASV=rownames(b),family_key=fkey,family_label=fam),'family_membership.tsv')
# Pseudocount sensitivity, including zero baseline flags, with no p-value gating.
sens<-do.call(rbind,lapply(c(.1,.5,1),function(pc){z<-clr(b,pc);d<-sweep(z,1,z[,1],'-')/log(2);data.frame(ASV=rownames(b),pseudocount_reads=pc,delta_CLR_log2_T3=d[,4],Class=ifelse(d[,2]<=d[,3]&d[,3]<=d[,4]&d[,4]>=1,'Sustained',ifelse(apply(d[,2:4],1,max)>=1,'Bloom','None')))}));w(sens,'incubation_pseudocount_sensitivity.tsv')
# Preserve and independently reproduce historical limma with original 156 ASVs.
old<-a[ki,inc];zold<-clr(old);des<-model.matrix(~c(0,1,2,3));fit<-eBayes(lmFit(zold,des),trend=T,robust=T);tt<-topTable(fit,coef=2,number=Inf,sort.by='none');p<-ifelse(tt$logFC>0,tt$P.Value/2,1-tt$P.Value/2)
lmout<-data.frame(ASV=rownames(tt),slope=tt$logFC,p_one_sided=p,BH=p.adjust(p,'BH'),residual_df=fit$df.residual);w(lmout,'historical_limma_reproduced.tsv')
oldcand<-lmout$ASV[lmout$BH<.05 & lmout$slope>0]
# Plots include historical 16 for traceability, with equal sizes; all bacterial trajectories tabulated.
plotfile<-function(name,fun,width=10,height=7){pdf(file.path(fig,paste0(name,'.pdf')),width=width,height=height);fun();dev.off();png(file.path(fig,paste0(name,'.png')),width=width,height=height,units='in',res=160);fun();dev.off()}
sel<-match(oldcand,ar$ID);sel<-sel[!is.na(sel)];sel<-sel[order(ar$WT[sel],decreasing=T)]
plotfile('Figure_10_descriptive_CLR',function(){par(mar=c(5,15,1,1));v<-ar$delta_CLR_log2_T3[sel];yy<-rev(seq_along(sel));plot(v,yy,xlim=range(c(0,v)),yaxt='n',ylab='',xlab='Change in CLR / ln(2), T3 versus WT',pch=ifelse(ar$Class[sel]=='Sustained',19,1),col='#8b2222');segments(0,yy,v,yy,col='#8b2222');axis(2,at=yy,labels=ar$Label[sel],las=2,cex.axis=.8);abline(v=c(0,1),lty=c(1,3),col='gray');legend('bottomright',c('Sustained','Bloom'),pch=c(19,1),bty='n')},11,7)
plotfile('Figure_9_descriptive_trajectories',function(){par(mfrow=c(4,4),mar=c(3,3,2,1));for(j in sel){plot(c(0,1,2,5),100*br[j,],type='b',pch=19,xlab='Reported day',ylab='Relative abundance (%)',main=ar$Label[j],cex.main=.7)}} ,12,10)
top<-order(apply(sweep(f,2,colSums(f),'/'),1,max),decreasing=T)[1:min(12,nrow(f))]
plotfile('Figure_S6_family_trajectories',function(){par(mfrow=c(4,3),mar=c(3,4,2,1));for(j in top)plot(c(0,1,2,5),100*as.numeric(fr[j,c('WT','T1','T2','T3')]),type='b',pch=19,xlab='Reported day',ylab='Relative abundance (%)',main=substr(fr$Label[j],1,55),cex.main=.75)},12,10)
# Composition plots retain every group; missing taxonomy explicitly labelled.
composition<-function(x,rank,name){g<-tx[rownames(x),rank];g[is.na(g)]<-'Unassigned';ag<-rowsum(x,g);rr<-sweep(ag,2,colSums(ag),'/');w(data.frame(Taxon=rownames(rr),mean_relative_abundance=rowMeans(rr),rr),paste0(name,'.tsv'));top<-head(order(rowMeans(rr),decreasing=T),10);rr2<-rr[top,,drop=F];if(length(top)<nrow(rr))rr2<-rbind(rr2,Other=colSums(rr[-top,,drop=F]));plotfile(name,function(){par(mar=c(6,4,1,10),xpd=T);barplot(rr2,col=hcl.colors(nrow(rr2),'Spectral'),border=NA,las=2,cex.names=if(ncol(rr2)>10).4 else 1,ylab='Relative abundance');legend('topright',inset=c(-.3,0),legend=rownames(rr2),fill=hcl.colors(nrow(rr2),'Spectral'),cex=.6,bty='n')},12,6)}
composition(e,'phylum','Figure_5_environmental_phyla');composition(b,'phylum','Figure_7_incubation_phyla');composition(b,'order','Figure_8_incubation_orders')
# Community diversity: retain historical count-based Bray-Curtis and provide depth-normalized sensitivity.
meta<-md[env,];meta$Season<-season(meta$Date);meta$Site<-factor(meta$Site);meta$Tide_Flow<-trimws(meta$Tide_Flow);meta$Tide_Flow[meta$Tide_Flow=='fllod']<-'flood'
tr<-ape::keep.tip(phy_tree(ps),rownames(e)); if(!ape::is.rooted(tr))tr<-ape::root(tr,outgroup=tr$tip.label[1],resolve.root=T)
al<-data.frame(SampleID=env,Observed=colSums(e>0),Shannon=diversity(t(e)),Faith_PD=pd(t(e),tr,include.root=T)$PD,meta)
w(al,'alpha_diversity.tsv');ast<-list();pair<-list();bst<-list();disp<-list()
for(g in c('Site','Season','Tide_Flow')){selg<-!is.na(meta[[g]]);if(g=='Tide_Flow')selg<-meta[[g]]%in%c('ebb','flood');grp<-factor(meta[[g]][selg]);for(v in c('Observed','Shannon','Faith_PD')){kk<-kruskal.test(al[[v]][selg]~grp);ast[[paste(g,v)]]<-data.frame(group=g,metric=v,H=unname(kk$statistic),df=unname(kk$parameter),p=kk$p.value);pp<-pairwise.wilcox.test(al[[v]][selg],grp,p.adjust.method='BH',exact=FALSE)$p.value; pair[[paste(g,v)]]<-data.frame(group=g,metric=v,as.data.frame(as.table(pp)))}
 for(scale in c('counts','proportions')){mat<-if(scale=='counts')t(e)else t(er);dd<-vegdist(mat[selg,],method='bray');set.seed(555);ad<-adonis2(dd~grp,permutations=999);bst[[paste(g,scale)]]<-data.frame(group=g,scale=scale,n=sum(selg),R2=ad$R2[1],F=ad$F[1],p=ad$`Pr(>F)`[1]);bd<-betadisper(dd,grp);set.seed(555);bt<-permutest(bd,permutations=999);disp[[paste(g,scale)]]<-data.frame(group=g,scale=scale,F=bt$tab$F[1],p=bt$tab$`Pr(>F)`[1])}}
w(do.call(rbind,ast),'alpha_omnibus.tsv');w(do.call(rbind,pair),'alpha_pairwise_BH.tsv');w(do.call(rbind,bst),'beta_permanova.tsv');w(do.call(rbind,disp),'beta_dispersion.tsv')
ord<-cmdscale(vegdist(t(e),'bray'),k=2,eig=T);w(data.frame(SampleID=env,ord$points,meta),'ordination.tsv');plotfile('Figure_6_MDS',function(){par(mfrow=c(1,2));for(g in c('Site','Season')){fac<-factor(meta[[g]]);plot(ord$points,col=as.integer(fac),pch=as.integer(meta$Site)+14,xlab='MDS 1',ylab='MDS 2');legend('topright',legend=levels(fac),col=seq_along(levels(fac)),pch=19,bty='n')}})
# Environmental matching is explicit and checked; no imputed temperature.
rate<-read.delim('acetaldehyde_degradation_code/rate_metadata.tsv');meta$Sample_Num<-as.integer(meta$Sample_Num);stopifnot(!anyDuplicated(rate$Sample_Num));mm<-merge(meta,rate,by='Sample_Num');mm<-mm[!is.na(mm$Acet_Deg),];mm<-mm[order(mm$Date,mm$Site),];stopifnot(!anyDuplicated(mm$SampleID),all(as.Date(mm$Date)==as.Date(mm$Rate_Date,'%d-%b-%y')))
y<-mm$Acet_Deg;X<-t(clr(er[,mm$SampleID]));present<-rowSums(e[,mm$SampleID])>0;X<-X[,present,drop=F]; n<-length(y);w(mm,'Table_S5_matched_samples.tsv')
# rank outcome and CLR predictors; nuisance site + meteorological season fixed effects, no interactions.
Z<-model.matrix(~Site+Season,mm);Q<-qr(Z);yr<-rank(y);xr<-apply(X,2,rank);Yres<-qr.resid(Q,yr);Xres<-qr.resid(Q,xr)
rho<-as.vector(cor(xr,yr));partial<-as.vector(cor(Xres,Yres));df<-n-Q$rank-1
ptval<-2*pt(-abs(partial*sqrt(df/(1-partial^2))),df)
# Freedman-Lane residual cyclic shifts within chronological site series: exhaustive combinations, identity included.
groups<-split(seq_len(n),mm$Site);comb<-expand.grid(lapply(groups,function(i)0:(length(i)-1)));Yperm<-matrix(NA_real_,n,nrow(comb))
for(k in seq_len(nrow(comb))){idx<-seq_len(n);for(g in seq_along(groups)){ii<-groups[[g]];idx[ii]<-ii[(seq_along(ii)-1+comb[k,g])%%length(ii)+1]};Yperm[,k]<-Yres[idx]}
Yperm<-qr.resid(Q,Yperm);Xn<-sweep(Xres,2,sqrt(colSums(Xres^2)),'/');Yn<-sweep(Yperm,2,sqrt(colSums(Yperm^2)),'/');rp<-crossprod(Xn,Yn);pcirc<-rowMeans(abs(rp)>=abs(partial)-1e-12)
# Ordinary unadjusted permutation baseline for revised bacterial set.
set.seed(555);yp<-replicate(50000,sample(yr));xp<-scale(xr);yp<-scale(yp);rp0<-crossprod(xp,yp)/(n-1);p0<-(1+rowSums(abs(rp0)>=abs(rho)-1e-12))/50001
rm(rp0,yp,rp,Yperm)
# Moving-block bootstrap within each site, block length 3 visits, rerank and refit each draw.
set.seed(555);boot<-matrix(NA_real_,ncol(X),2000)
for(k in 1:2000){idx<-unlist(lapply(groups,function(ii){L<-length(ii);starts<-sample.int(L,ceiling(L/3),replace=T);ii[head(unlist(lapply(starts,function(s)(s-1+0:2)%%L+1)),L)]}));qb<-qr(Z[idx,,drop=F]);if(qb$rank<ncol(Z))next;yb<-qr.resid(qb,rank(y[idx]));xb<-qr.resid(qb,apply(X[idx,,drop=F],2,rank));boot[,k]<-suppressWarnings(as.vector(cor(xb,yb)))}
ci<-t(apply(boot,1,quantile,c(.025,.975),na.rm=T));cand<-colnames(X)%in%oldcand
ans<-data.frame(ASV=colnames(X),n=n,rho_unadjusted=rho,p_perm=p0,BH_unadjusted=p.adjust(p0,'BH'),partial_rho=partial,partial_t_p=ptval,BH_partial_t=p.adjust(ptval,'BH'),p_cyclic=pcirc,BH_cyclic=p.adjust(pcirc,'BH'),block_CI_low=ci[,1],block_CI_high=ci[,2],n_boot_valid=rowSums(is.finite(boot)),historical_incubation_candidate=cand)
ans$BH_candidate_cyclic<-NA;ans$BH_candidate_cyclic[cand]<-p.adjust(pcirc[cand],'BH');ans$BH_candidate_unadjusted<-NA;ans$BH_candidate_unadjusted[cand]<-p.adjust(p0[cand],'BH');ans<-cbind(ans,tx[ans$ASV,,drop=F]);w(ans,'Table_S6_environmental_associations.tsv')
w(data.frame(term=colnames(Z),VIF=c(NA,sapply(2:ncol(Z),function(j)1/(1-summary(lm(Z[,j]~Z[,-c(1,j),drop=F]))$r.squared)))),'covariate_redundancy.tsv');w(as.data.frame(table(mm$Site,mm$Season)),'site_season_counts.tsv')
# Temporal residual diagnostics describe dependence; irregular visit intervals preclude claims of equal spacing.
w(do.call(rbind,lapply(groups,function(ii)data.frame(Site=as.character(mm$Site[ii[1]]),n=length(ii),min_gap_days=min(diff(as.Date(mm$Date[ii]))),max_gap_days=max(diff(as.Date(mm$Date[ii]))),residual_lag1=cor(head(Yres[ii],-1),tail(Yres[ii],-1))))),'temporal_diagnostics.tsv')
plotfile('Figure_S3_environmental_sensitivity',function(){ii<-head(order(ans$BH_unadjusted,-ans$rho_unadjusted),20);par(mar=c(5,10,1,1));yy<-rev(seq_along(ii));plot(ans$partial_rho[ii],yy,xlim=c(-1,1),yaxt='n',ylab='',xlab='Site- and season-adjusted rank association',pch=19);segments(ans$block_CI_low[ii],yy,ans$block_CI_high[ii],yy);axis(2,at=yy,labels=paste(ans$order[ii],ans$ASV[ii]),las=2,cex.axis=.7);abline(v=0,lty=2)})
cat('Bacterial environmental ASVs:',nrow(e),'samples:',ncol(e),'matched:',n,'tested:',ncol(X),'\nIncubation bacterial ASVs:',nrow(b),'families:',nrow(f),'\n');print(table(ar$Class));print(table(fr$Class));cat('Positive unadjusted BH:',sum(ans$rho_unadjusted>0&ans$BH_unadjusted<.05),'positive cyclic BH:',sum(ans$partial_rho>0&ans$BH_cyclic<.05),'\n');print(ans[ans$ASV=='sq11',c(1:14)]);print(do.call(rbind,bst));print(do.call(rbind,ast));print(head(fr[order(-fr$change_percentage_points),1:11],8));capture.output(sessionInfo(),file=file.path(out,'rerun_sessionInfo.txt'))
