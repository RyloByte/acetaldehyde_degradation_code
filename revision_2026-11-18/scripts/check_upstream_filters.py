from pathlib import Path
from collections import Counter
import pandas as pd,numpy as np,json,re,zipfile
root=Path('/home/ryan/Projects/PI/Clark');out=root/'revision_2026-11-18/audit'
seq={};name=None
for l in (root/'results/phyloseq_dump/refseq.fasta').read_text().splitlines():
 if l.startswith('>'):name=l[1:].split()[0];seq[name]=''
 else:seq[name]+=l.strip()
rev={s:k for k,s in seq.items()};otu=pd.read_csv(root/'results/phyloseq_dump/otu_table.tsv',sep='\t',index_col=0)
rows=[];unique=set();sample_rows=[]
for path in sorted((root/'ClarkLab/EstuaryMicrobiome/results/ssu_pipeline').glob('*/ASVs.tsv')):
 d=pd.read_csv(path,sep='\t');sid=path.parent.name.split('_')[0];total=int(d.iloc[:,1].sum());present=set();matches=0
 for s,c in d.itertuples(index=False,name=None):
  unique.add(s);a=rev.get(s);v=int(otu.loc[a,sid]) if a and sid in otu else 0
  rows.append((sid,a or '',len(s),int(c),c/total,v,a is not None,v>0))
  if v>0:present.add(a);matches+=1
 pos=set(otu.index[otu[sid]>0]) if sid in otu else set()
 sample_rows.append((sid,len(d),matches,len(pos),len(pos-present),total,int(otu[sid].sum()) if sid in otu else 0))
d=pd.DataFrame(rows,columns=['sample','ASV','length','processing_count','processing_fraction','export_count','sequence_in_export','present_in_same_sample'])
d.to_csv(out/'upstream_sequence_comparison.tsv',sep='\t',index=False)
pd.DataFrame(sample_rows,columns=['sample','processing_ASVs','matched_positive_ASVs','export_positive_ASVs','export_positive_not_in_processing','processing_reads','export_reads']).to_csv(out/'upstream_sample_comparison.tsv',sep='\t',index=False)
summary={'processing_samples':len(sample_rows),'processing_unique_sequences':len(unique),'export_unique_sequences':len(rev),'unique_sequence_intersection':len(unique&rev.keys()),'export_sequences_absent_from_all_local_outputs':len(rev.keys()-unique),'processing_sequences_absent_from_export':len(unique-rev.keys()),'processing_length_range':[int(d.length.min()),int(d.length.max())],'export_length_range':[min(map(len,seq.values())),max(map(len,seq.values()))]}
for label,mask in [('same_sample',d.present_in_same_sample),('any_sample',d.sequence_in_export)]:
 z={}
 for col in ['processing_count','processing_fraction','length']:
  a=d.loc[mask,col];b=d.loc[~mask,col]
  z[col]={'retained_min':float(a.min()),'retained_max':float(a.max()),'absent_min':float(b.min()),'absent_max':float(b.max()),'absent_within_retained_range':int(b.between(a.min(),a.max()).sum())}
 summary[label]=z
m=d[d.present_in_same_sample];summary['matched_positive_cells']={'n':len(m),'equal':int((m.export_count==m.processing_count).sum()),'increased':int((m.export_count>m.processing_count).sum()),'decreased':int((m.export_count<m.processing_count).sum())}
# Threshold consistency: a single lower bound preserving all retained values cannot exclude missing values >= min(retained).
summary['interpretation']='Neither simple abundance threshold nor one length interval exactly explains retention if absent values lie inside retained ranges; increased counts also rule out pure filtering or subsampling of these exact outputs.'
# Check executable scripts inside local archives, without extracting or executing.
archives={}
for p in root.rglob('*.zip'):
 if 'revision_' in str(p.relative_to(root)):continue
 with zipfile.ZipFile(p) as z: archives[str(p.relative_to(root))]=[n for n in z.namelist() if n.lower().endswith(('.r','.py','.sh','.ipynb','.rmd','.rhistory'))]
summary['archive_script_members']=archives
(out/'upstream_filter_inference.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))
