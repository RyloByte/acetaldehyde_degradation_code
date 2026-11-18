suppressPackageStartupMessages({library(phyloseq);library(limma)})
root <- normalizePath('.'); out <- file.path(root,'revision_2026-11-18/outputs')
w <- function(x,f) write.table(x,file.path(out,f),sep='\t',quote=FALSE,row.names=FALSE)
ps <- readRDS('results/phyloseq_dump/phyloseq_rebuilt.rds')
m <- as(sample_data(ps),'data.frame'); tx <- as(tax_table(ps),'matrix'); a <- as(otu_table(ps),'matrix'); if(!taxa_are_rows(ps)) a<-t(a)
cat('RDS dimensions',dim(a),'\n');print(m)
w(data.frame(ASV=rownames(tx),tx),'taxonomy_audit.tsv')
org <- apply(tx,1,function(x) any(grepl('chloroplast|mitochond|plastid',x,ignore.case=TRUE)))
w(data.frame(ASV=rownames(tx),organelle=org,domain=tx[,'domain'],total=rowSums(a)),'target_audit.tsv')
env <- setdiff(colnames(a),paste0('WA',5971:5985)); rel<-sweep(a[,env],2,colSums(a[,env]),'/'); keep<-rowSums(rel>0.0005)>=3|apply(rel,1,max)>=0.005
cat('Environmental',length(env),'filter',sum(keep),'organelle',sum(keep&org),'domains\n');print(table(tx[keep,'domain'],useNA='always'))
rate<-read.delim('acetaldehyde_degradation_code/rate_metadata.tsv'); m$Sample_Num<-as.integer(gsub('x','',m$Sample_Num)); mm<-merge(m,rate,by='Sample_Num');mm<-mm[mm$SampleID %in% env & !is.na(mm$Acet_Deg)&!grepl('t',mm$Site),]; cat('Matched',nrow(mm),'unique dates',length(unique(mm$Date)),'\n'); w(mm,'matched_metadata.tsv');print(table(mm$Site));print(mm[,c('SampleID','Date','Rate_Date')]);
inc<-c('WA5960','WA5974','WA5975','WA5976'); r<-sweep(a[,inc],2,colSums(a[,inc]),'/'); ki<-rowSums(r>0.0005)>=3|apply(r,1,max)>=0.005; cat('Incubation',sum(ki),'organelle',sum(ki&org),'\n');print(m[inc,]);
lim<-read.delim('results/incubations/asv_limma_trend_results.tsv');print(lim[lim$q_greater<.05,c('ASV','slope_CLR_per_step','q_greater')]);
for(id in c('sq235','sq220')) {j<-grep(paste0('^',id,'(;|$)'),rownames(a));cat(id, 'environmental max',max(rel[j,]),'prevalence',sum(rel[j,]>.0005),'total',sum(a[j,env]),'\n')}
for(f in c('combination_analysis_full/full_asv_spearman_clr_all.tsv','combination_analysis_candidates/candidates_asv_spearman_clr_all.tsv')) {z<-read.delim(file.path('results/correlations_clr',f));cat(f,nrow(z),'positive BH',sum(z$p_adj<.05 & z$Spearman_rho>0,na.rm=T),'\n');print(z[z$p_adj<.05 & z$Spearman_rho>0,1:4])}
capture.output(sessionInfo(),file=file.path(out,'audit_sessionInfo.txt'))
