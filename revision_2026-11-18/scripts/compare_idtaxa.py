from pathlib import Path
import pandas as pd,json
R=Path('.');A=R/'revision_2026-11-18/audit'
def fasta(p):
 d={};n=None
 for l in p.read_text().splitlines():
  if l.startswith('>'):n=l[1:].split()[0];d[n]=''
  else:d[n]+=l.strip()
 return d
rev={v:k for k,v in fasta(R/'results/phyloseq_dump/refseq.fasta').items()};t=pd.read_csv(R/'results/phyloseq_dump/taxonomy_table.tsv',sep='\t',index_col=0,keep_default_na=False);ranks=['domain','phylum','class','order','family','genus','species'];rows=[]
for p in sorted((R/'ClarkLab/EstuaryMicrobiome/results/ssu_pipeline').glob('*/assign_taxonomy/taxa.tsv')):
 seq=fasta(p.parent.parent/'chimera_removal/ASVs.nochim.fasta');tax=pd.read_csv(p,sep='\t',keep_default_na=False)
 for _,x in tax.iterrows():
  a=rev.get(seq.get(x['Sequence'],''))
  if a:
   old=tuple(str(t.loc[a,k]) for k in ranks);local=tuple(str(x[k]) for k in ranks)
   rows.append([p.parent.parent.name,a,*local,old==local,*[old[i]==local[i] for i in range(7)]])
d=pd.DataFrame(rows,columns=['sample','ASV',*ranks,'full_match',*[k+'_match' for k in ranks]])
d.to_csv(A/'idtaxa_sequence_matched_comparison.tsv',sep='\t',index=False)
u=d.drop_duplicates(['ASV',*ranks]);group=d.groupby('ASV').full_match
s={'matched_sample_sequence_records':len(d),'distinct_export_ASVs_matched':d.ASV.nunique(),'records_full_rank_agreement':int(d.full_match.sum()),'distinct_ASVs_all_records_agree':int(group.all().sum()),'distinct_ASVs_any_record_agrees':int(group.any().sum()),'unique_ASV_lineages_compared':len(u),'unique_ASV_lineages_full_agreement':int(u.full_match.sum()),'rank_agreement_records':{k:int(d[k+'_match'].sum()) for k in ranks},'note':'Matched by exact nucleotide sequence, not local sq identifiers. Missing assignments compared as literal NA; agreement is not independent proof of classifier identity.'}
ids=pd.read_csv(R/'revision_2026-11-18/outputs/environmental_bacterial_counts.tsv',sep='\t').ASV
z=d[d.ASV.isin(ids)];g=z.groupby('ASV').full_match
s['retained_888_screen']={'matched_ASVs':z.ASV.nunique(),'ASVs_all_records_agree':int(g.all().sum()),'ASVs_any_record_agrees':int(g.any().sum()),'unmatched_ASVs':len(ids)-z.ASV.nunique()}
(A/'idtaxa_agreement_summary.json').write_text(json.dumps(s,indent=2));print(json.dumps(s,indent=2))
