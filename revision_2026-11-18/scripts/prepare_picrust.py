import csv
from pathlib import Path
out=Path('revision_2026-11-18/outputs')
f=out/'environmental_bacterial_counts.tsv'
(out/'picrust_bacterial_input.tsv').write_bytes(f.read_bytes())
ids={r['ASV'] for r in csv.DictReader(f.open(),delimiter='\t')};seq={};name=''
for line in Path('results/phyloseq_dump/refseq.fasta').read_text().splitlines():
 if line.startswith('>'):name=line[1:];seq[name]=''
 else:seq[name]+=line
(out/'picrust_bacterial_input.fasta').write_text(''.join('>'+k+'\n'+v+'\n' for k,v in seq.items() if k in ids))
