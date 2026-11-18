from pathlib import Path
import pandas as pd, numpy as np, json, hashlib
R=Path('.');O=R/'revision_2026-11-16/outputs';P=R/'results/picrust2_review/picrust2'
fil=pd.read_csv(O/'filter_ledger.tsv',sep='\t').set_index('ASV'); allowed=set(fil.index[fil.environmental_abundance_rule & fil.bacterial_target])
mark=pd.read_csv(P/'combined_marker_predicted_and_nsti.tsv.gz',sep='\t').set_index('sequence');mark.join(fil[['bacterial_target','organelle']]).to_csv(O/'picrust_marker_QC.tsv',sep='\t')
ec=pd.read_csv(P/'bac_EC_predicted.tsv.gz',sep='\t',index_col=0)
func=['1.2.1.3','1.2.1.4','1.1.1.1','6.2.1.1']; ids=['sq11','sq99','sq390','sq113','sq100','sq162','sq235','sq220','sq3','sq13','sq31','sq38','sq61','sq70','sq8','sq15','sq30','sq34','sq64','sq88','sq101','sq193','sq465','sq701']
z=ec.reindex(ids).reindex(columns=func);z.index.name='ASV';z['in_prediction_table']=z.index.isin(ec.index);z=z.join(mark[['metadata_NSTI','16S_rRNA_Count']],how='left');z.to_csv(O/'Table_S2_predicted_EC_audit.tsv',sep='\t')
# Correct abundance summation: normalized within-function contributions sum to one, not functional abundances.
agg=[];check=[];retained=set(); nsamp=set()
for d in pd.read_csv(P/'EC_metagenome_out/pred_metagenome_contrib.tsv.gz',sep='\t',chunksize=200000):
 retained.update(d.taxon); nsamp.update(d['sample']);check.append(d.groupby(['sample','function']).norm_taxon_function_contrib.sum());d=d[d.taxon.isin(allowed)];agg.append(d.groupby(['sample','function']).taxon_function_abun.sum())
a=pd.concat(agg).groupby(level=[0,1]).sum();a.to_csv(O/'picrust_bacterial_sample_EC_abundance.tsv.gz',sep='\t');q=pd.concat(check).groupby(level=[0,1]).sum();
summary={'marker_sequences':len(mark),'EC_predicted_sequences':len(ec),'contribution_sequences':len(retained),'contribution_samples':len(nsamp),'retained_bacterial_contribution_sequences':len(retained&allowed),'organelle_contribution_sequences':len(retained & set(fil.index[fil.organelle])),'normalized_contribution_sum_range':[float(q.min()),float(q.max())],'NSTI_range':[float(mark.metadata_NSTI.min()),float(mark.metadata_NSTI.max())]}
(O/'picrust_audit.json').write_text(json.dumps(summary,indent=2));print(summary);print(z)
# Export appropriate bacterial-only inputs for a provenance-recorded prediction rerun.
counts=pd.read_csv(O/'environmental_bacterial_counts.tsv',sep='\t');counts.to_csv(O/'picrust_bacterial_input.tsv',sep='\t',index=False)
seq={};name=None
for line in (R/'results/phyloseq_dump/refseq.fasta').read_text().splitlines():
 if line.startswith('>'):name=line[1:].split()[0];seq[name]=''
 else:seq[name]+=line.strip()
with (O/'picrust_bacterial_input.fasta').open('w') as f:
 for name in counts.ASV:f.write('>'+name+'\n'+seq[name]+'\n')
# Check the relationship of exported sequences/counts to archived per-sample processing.
seq2id={s:k for k,s in seq.items()};orig=pd.read_csv(R/'results/phyloseq_dump/otu_table.tsv',sep='\t',index_col=0);rows=[]
for path in (R/'ClarkLab/EstuaryMicrobiome/results/ssu_pipeline').glob('*/ASVs.tsv'):
 d=pd.read_csv(path,sep='\t');sid=path.parent.name.split('_')[0]; match=d.iloc[:,0].map(seq2id);ok=match.notna(); same=0
 if sid in orig:
  same=int(np.sum(orig.loc[match[ok],sid].to_numpy()==d.loc[ok].iloc[:,1].to_numpy()))
 rows.append({'SampleID':sid,'archived_sequences':len(d),'exact_sequence_matches':int(ok.sum()),'exact_count_matches':same})
pd.DataFrame(rows).to_csv(O/'sequence_processing_linkage.tsv',sep='\t',index=False)
