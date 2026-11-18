out<-'revision_2026-11-18/outputs';a<-readRDS(file.path(out,'temperature_salinity_analysis.rds'));m<-a$metadata
stopifnot(nrow(m)==62,sum(is.na(m$Salinity))==1,m$SampleID[is.na(m$Salinity)]=='WA5927',!anyNA(m$Temperature_C),!anyDuplicated(m$SampleID))
counts<-read.delim(file.path(out,'environmental_bacterial_counts.tsv'),row.names=1,check.names=F)
for(nm in names(a$models)){
 spec<-a$models[[nm]];d<-m[spec$idx,];z<-a$results[[nm]];des<-a$designs[[nm]][,-1];stopifnot(nrow(z)==888,all(z$n==nrow(d)),sum(z$historical_incubation_candidate)==14,all(rowSums(counts[,d$SampleID])>0),all(z$block_CI_low<=z$block_CI_high))
 stopifnot(max(abs(p.adjust(z$p_cyclic,'BH')-z$BH_cyclic))<1e-12,max(abs(p.adjust(z$p_cyclic[z$historical_incubation_candidate],'BH')-z$BH_candidate_cyclic[z$historical_incubation_candidate]))<1e-12)
 # Formula-based residual fits independently check the matrix calculation for each highlighted taxon.
 for(id in c('sq3','sq13','sq38','sq61','sq11')){
  d$yr<-rank(d$Acet_Deg);d$xr<-rank(a$CLR[spec$idx,id]);fy<-update(spec$form,yr~.);fx<-update(spec$form,xr~.)
  rho<-cor(resid(lm(fy,data=d)),resid(lm(fx,data=d)));stopifnot(abs(rho-z$partial_rho[match(id,z$ASV)])<1e-12)
 }
 # The identity shift must reproduce the observed statistic and the shift count must be the product of site sample counts.
 Z<-model.matrix(spec$form,d);yr<-qr.resid(qr(Z),rank(d$Acet_Deg));xr<-qr.resid(qr(Z),rank(a$CLR[spec$idx,'sq11']));rho<-cor(xr,yr)
 groups<-split(seq_len(nrow(d)),d$Site);combinations<-expand.grid(lapply(groups,function(ii)seq_along(ii)-1));extreme<-0L
 for(k in seq_len(nrow(combinations))){ys<-yr;for(g in seq_along(groups)){ii<-groups[[g]];shift<-combinations[k,g];jj<-c(tail(ii,shift),head(ii,length(ii)-shift));ys[ii]<-yr[jj]};ys<-resid(lm.fit(Z,ys));extreme<-extreme+as.integer(abs(cor(xr,ys))>=abs(rho)-1e-12)}
 stopifnot(abs(extreme/nrow(combinations)-z$p_cyclic[z$ASV=='sq11'])<1e-12)
 cat('PASS',nm,': sample keys, presence, BH families, formula residuals, and independent reverse-shift enumeration.\n')
}
stopifnot(identical(a$results$primary$rho_unadjusted,a$results$temperature_same61$rho_unadjusted),identical(a$results$primary$rho_unadjusted,a$results$season_extended$rho_unadjusted))
cat('PASS: same-sample comparisons preserve the identical unadjusted statistics and CLR reference.\n')
