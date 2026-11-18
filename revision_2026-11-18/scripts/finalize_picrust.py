"""Run after PICRUSt2 completes; fail if any requested prediction stage is absent."""
from pathlib import Path
import pandas as pd,numpy as np,json,hashlib,subprocess
D=Path('revision_2026-11-18');O=D/'outputs';P=O/'picrust2_bacterial'
required=['combined_marker_predicted_and_nsti.tsv.gz','bac_EC_predicted.tsv.gz','bac_KO_predicted.tsv.gz','EC_metagenome_out/pred_metagenome_unstrat.tsv.gz','KO_metagenome_out/pred_metagenome_unstrat.tsv.gz','pathways_out/path_abun_unstrat.tsv.gz']
for f in required:assert (P/f).is_file(),f
marker=pd.read_csv(P/required[0],sep='\t').set_index('sequence');ec=pd.read_csv(P/'bac_EC_predicted.tsv.gz',sep='\t',index_col=0);old=pd.read_csv(O/'Table_S2_predicted_EC_audit.tsv',sep='\t',index_col=0);func=['1.2.1.3','1.2.1.4','1.1.1.1','6.2.1.1']
z=ec.reindex(old.index).reindex(columns=func);z['in_prediction_table']=z.index.isin(ec.index);z=z.join(marker[['metadata_NSTI','16S_rRNA_Count']]);z.index.name='ASV';tax=pd.read_csv(O/'filter_ledger.tsv',sep='\t',index_col=0);z=z.join(tax[['order','family','genus']]);hist=pd.read_csv(O/'historical_limma_reproduced.tsv',sep='\t');z['historical_incubation_candidate']=z.index.isin(hist.loc[(hist.BH<.05)&(hist.slope>0),'ASV']);z.to_csv(O/'Table_S2_predicted_EC_FINAL.tsv',sep='\t')
ret=pd.read_csv(P/'EC_metagenome_out/seqtab_norm.tsv.gz',sep='\t',index_col=0);w=pd.read_csv(P/'EC_metagenome_out/weighted_nsti.tsv.gz',sep='\t');counts=pd.read_csv(O/'picrust_bacterial_input.tsv',sep='\t',index_col=0)
excluded=counts.index.difference(ret.index);qc=pd.DataFrame({'original_reads':counts.sum(),'retained_reads':counts.loc[counts.index.intersection(ret.index)].sum()});qc['retained_fraction']=qc.retained_reads/qc.original_reads;qc.to_csv(O/'picrust_FINAL_sample_retention.tsv',sep='\t');marker.to_csv(O/'picrust_FINAL_NSTI.tsv',sep='\t')
# The actual unstratified tables are the abundance-weighted sample-level profiles.
for kind,file in [('EC','EC_metagenome_out/pred_metagenome_unstrat.tsv.gz'),('KO','KO_metagenome_out/pred_metagenome_unstrat.tsv.gz'),('Pathway','pathways_out/path_abun_unstrat.tsv.gz')]:
 df=pd.read_csv(P/file,sep='\t',index_col=0);rows=[]
 for s in df:
  top=df[s].sort_values(ascending=False).head(8)
  rows.extend({'SampleID':s,'function':i,'predicted_abundance':v} for i,v in top.items())
 pd.DataFrame(rows).to_csv(O/f'picrust_FINAL_top8_{kind}.tsv',sep='\t',index=False)
# Independently verify selected sample-level EC totals from counts and marker copy numbers.
observed=pd.read_csv(P/'EC_metagenome_out/pred_metagenome_unstrat.tsv.gz',sep='\t',index_col=0)
normalized=counts.loc[ret.index].div(marker.loc[ret.index,'16S_rRNA_Count'],axis=0).round(2)
assert np.allclose(normalized,ret.loc[normalized.index,normalized.columns]), 'Marker normalization mismatch'
expected=ec.loc[ret.index,func].T.dot(normalized)
assert np.allclose(expected.to_numpy(),observed.loc[func,expected.columns].to_numpy(),rtol=1e-7,atol=.011), 'Selected EC abundance reconstruction mismatch'
(D/'audit/picrust_final_validation.txt').write_text('PASS: selected sample-level EC totals reproduce predicted copy numbers multiplied by counts normalized to predicted 16S copy number and rounded to two decimals, as implemented by PICRUSt2 (output tolerance 0.011).\n')
changed=(z[func]-old[func]).abs().max().max()
report={'status':'completed','PICRUSt2_version':'2.6.2','input_ASVs':len(counts),'input_samples':len(counts.columns),'marker_placed_ASVs':len(marker),'EC_contribution_retained_ASVs':len(ret),'excluded_ASVs':list(excluded),'excluded_NSTI':marker.reindex(excluded).metadata_NSTI.to_dict(),'NSTI_all_range':[float(marker.metadata_NSTI.min()),float(marker.metadata_NSTI.max())],'weighted_NSTI_min':float(w.select_dtypes(include='number').min().min()),'weighted_NSTI_max':float(w.select_dtypes(include='number').max().max()),'weighted_NSTI_table':w.to_dict(orient='records'),'minimum_sample_read_retention':float(qc.retained_fraction.min()),'maximum_selected_EC_change_vs_archived':float(changed)}
(O/'picrust_FINAL_report.json').write_text(json.dumps(report,indent=2));print(json.dumps({k:v for k,v in report.items() if k!='weighted_NSTI_table'},indent=2))
# Snapshot reference files and environment metadata used by this run, without copying large databases.
base=Path('/home/ryan/mambaforge-pypy3/envs/picrust2/lib/python3.9/site-packages/picrust2/default_files')
with (D/'audit/picrust_reference_checksums.tsv').open('w') as f:
 f.write('path\tsize_bytes\tsha256\n')
 for p in sorted(base.rglob('*')):
  if p.is_file():f.write(f'{p}\t{p.stat().st_size}\t{hashlib.file_digest(p.open("rb"),"sha256").hexdigest()}\n')
meta=Path('/home/ryan/mambaforge-pypy3/envs/picrust2/conda-meta');packages=[]
for p in meta.glob('*.json'):
 j=json.loads(p.read_text());packages.append({k:j.get(k) for k in ['name','version','build','channel']})
pd.DataFrame(packages).to_csv(D/'audit/picrust_rerun_environment.tsv',sep='\t',index=False)
