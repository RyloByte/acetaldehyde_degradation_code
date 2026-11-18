from pathlib import Path
import csv,re,hashlib
r=Path('/home/ryan/Projects/PI/Clark');a=r/'revision_2026-11-18/audit';rows=[]
def add(stage,name,version,status,source):rows.append(dict(stage=stage,component=name,version=version,evidence_status=status,source=source))
log='ClarkLab/EstuaryMicrobiome/results/workflow.log'
for n,v in [('SSU pipeline','0.8.0'),('Cutadapt','4.0'),('mappy','2.24'),('DADA2','1.22.0'),('VSEARCH','2.22.1'),('IDTAXA (log label; DECIPHER implementation)','2.22.0'),('Infernal/cmsearch','1.1.4'),('R','4.1.3'),('Python','3.10.6'),('SILVA SSU database','r138; SILVA_SSU_r138_2019.RData')]:add('2022 local read processing',n,v,'Recorded run',log)
add('2022 local read processing','Contaminant reference contents/release','Not established','Unresolved',log)
add('2022 local read processing','All transitive package dependencies','Not established','No complete historical environment lock located',log)
add('Tree construction','SSU-ALIGN / SSU-MASK','0.1.1','Recorded run','results/phyloseq_dump/asv_aligned/asv_aligned.ssu-align.log')
add('Tree construction','SSU-ALIGN reference model/mask','ssu-align-0p1.cm / ssu-align-0p1.mask','Recorded paths; standalone reference release unspecified','results/phyloseq_dump/asv_aligned/asv_aligned.ssu-align.log')
add('Tree construction','FastTree','2.1.11','Installed executable checked 2026-11-18; original run version unverified','/usr/bin/FastTree -help')
for p in sorted((r/'revision_2026-11-18/outputs').glob('*sessionInfo.txt')):
 s=p.read_text();m=re.search(r'R version (\S+)',s)
 if m:add('Revision R sessions','R',m[1],'Recorded session',str(p.relative_to(r)))
 for n,v in re.findall(r'\b([A-Za-z][A-Za-z0-9.]*)_([0-9][A-Za-z0-9.\-]*)',s):add('Revision R sessions',n,v,'Loaded in recorded session',str(p.relative_to(r)))
p=r/'acetaldehyde_degradation_code/clark_r_packages.tsv'
for d in csv.DictReader(p.open(),delimiter='\t'):add('Clark installed R package inventory',d['Package'],d['Version'],'Environment snapshot; presence does not prove use',str(p.relative_to(r)))
p=r/'acetaldehyde_degradation_code/clark_pip_freeze.txt'
for l in p.read_text().splitlines():
 if '==' in l:
  n,v=l.split('==',1);add('Clark Python package inventory',n,v,'Environment snapshot; presence does not prove use',str(p.relative_to(r)))
p=r/'acetaldehyde_degradation_code/clark_env_export.yml'
for l in p.read_text().splitlines():
 m=re.match(r'  - ([^= ]+)=([^= ]+)=(\S+)',l)
 if m:add('Clark conda environment inventory',m[1],m[2]+'; build '+m[3],'Environment snapshot; presence does not prove use',str(p.relative_to(r)))
p=a/'picrust_rerun_environment.tsv'
for d in csv.DictReader(p.open(),delimiter='\t'):add('PICRUSt2 rerun environment',d['name'],d['version'],'Rerun environment snapshot; presence does not prove use',str(p.relative_to(r)))
add('PICRUSt2 references','Bundled bacterial/archaeal references','PICRUSt2 2.6.2 distribution; individual file SHA-256 recorded','Reference files identified by checksums','revision_2026-11-18/audit/picrust_reference_checksums.tsv')
for p in sorted((r/'revision_2026-11-18/scripts').glob('*')):
 if p.is_file():add('Revision custom code',p.name,hashlib.sha256(p.read_bytes()).hexdigest(),'SHA-256 content identifier; no semantic version',str(p.relative_to(r)))
with (a/'software_versions_complete.tsv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
print('Inventory rows:',len(rows))
