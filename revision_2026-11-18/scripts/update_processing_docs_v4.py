from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
from lxml import etree as E
import copy,json,hashlib
from datetime import datetime,timezone
D=Path('revision_2026-11-18');W='http://schemas.openxmlformats.org/wordprocessingml/2006/main';NS={'w':W};author='Codex processing and taxonomy update';stamp=datetime.now(timezone.utc).isoformat(timespec='seconds').replace('+00:00','Z')
def tag(n):return '{'+W+'}'+n
def current(p):return ''.join(p.xpath('.//w:t[not(ancestor::w:del) and not(ancestor::w:moveFrom)]/text()',namespaces=NS))
def accept(root):
 root=copy.deepcopy(root)
 for x in list(root.iter()):
  if x.getparent() is None:continue
  n=E.QName(x).localname
  if E.QName(x).namespace!=W:continue
  if n in ['del','moveFrom'] or n.endswith('PrChange') or n in ['moveFromRangeStart','moveFromRangeEnd','moveToRangeStart','moveToRangeEnd']:x.getparent().remove(x)
  elif n in ['ins','moveTo']:
   par=x.getparent();i=par.index(x)
   for c in list(x):par.insert(i,c);i+=1
   par.remove(x)
 return root
versions='The analysis used R 4.4.3 with phyloseq 1.50.0, vegan 2.7-2, picante 1.8.2, ape 5.8-1, permute 0.9-8, nlme 3.1-168, Biostrings 2.74.1 and ggplot2 4.0.0. limma 3.62.1 was used to audit the historical model, not to infer replicated incubation treatment effects. The measured-environment adjustments, cyclic residual shifts, moving-block bootstraps and Benjamini–Hochberg corrections were implemented in custom R 4.4.3 code.'
upstream='Local November 2022 run records document SSU pipeline 0.8.0 under Python 3.10.6 and R 4.1.3, with Cutadapt 4.0, mappy 2.24, Infernal/cmsearch 1.1.4, DADA2 1.22.0, VSEARCH 2.22.1 and IDTAXA (logged version 2.22.0) using SILVA SSU r138 (SILVA_SSU_r138_2019.RData; confidence threshold 50).'
main_tail=upstream+' These records support a DADA2/IDTAXA workflow, rather than the former UNOISE/SINTAX/RDP description. Exact-sequence comparisons show substantial but incomplete agreement between local IDTAXA assignments and exported taxonomy; the comparison and processing settings are detailed in the Supporting Information. Counts in the exported tables exactly match the saved client_ps object, and retained counts are unchanged during reconstruction. However, the intervening step linking the local per-sample processing outputs to client_ps has not been identified, so the recorded upstream workflow cannot be attributed to that object without qualification.'
provenance='Sequence processing and input provenance. The saved phyloseq.RData/client_ps object and sanitized exports contain 42,025 ASVs across 81 samples. Exported counts exactly match the saved object after identifier sanitization. Reconstruction with load_phyloseq_from_dump.R aligns count, taxonomy, metadata, sequence and tree components and retains 41,666 ASVs across 81 samples; all retained counts are unchanged. '+upstream+' Recorded read-processing settings were terminal-N trimming, maximum ambiguous bases 0, minimum read length 50 bases, quality cutoff 15, removal of 10 bases from each read’s 3′ end, paired filtering with pair-filter any, and removal of V3–V4 primers CCTACGGGNGGCWGCAG and GACTACHVGGGTATCTAATCC. DADA2 commands specify maxEE 12, forward/reverse truncation 0 (no fixed-length truncation), minimum merging overlap 10 bases and maximum mismatch 1. VSEARCH chimera removal used uchime3_denovo with abskew 16. The contaminant-reference contents and release are not established. These settings describe the recorded run, not an independently verified recipe for generating client_ps. Across 69 available sample outputs, local final ASVs span 385–465 bases, whereas exported sequences span 342–471 bases; these are observed ranges, not configured length cutoffs. Identical-sequence counts can increase or decrease between local outputs and client_ps, and retained/omitted sequences overlap in abundance and length. Thus simple abundance or length filtering cannot explain the complete transformation. No script creating the original client_ps from those outputs was located. The former UNOISE/SINTAX/RDP account is not supported by the inspected run records. The downstream alignment and masking logs identify SSU-ALIGN/SSU-MASK 0.1.1, the bacterial model, ssu-align-0p1.cm and ssu-align-0p1.mask, with masking parameters --pf 0.9999 --pt 0.9999. Tree reconstruction is documented with FastTree -nt -gtr; the available executable reports FastTree 2.1.11, but a saved version record for the original tree-building run was not located.'
taxtext=' Taxonomy agreement was assessed by exact nucleotide sequence, not by the sample-local sq identifiers. Of the 42,025 exported ASVs, 24,277 have a matching sequence in the available local IDTAXA outputs. Among 53,611 matched sample–sequence records, 49,566 (92.5%) have identical assignments at all seven exported ranks, counting matching missing assignments as agreement. Of the 24,277 distinct matched ASVs, 22,355 have a fully matching lineage in at least one local record and 21,713 agree in every matched record. For the 888 retained environmental bacterial ASVs, 865 match a local sequence, 850 have at least one fully matching lineage, and 751 agree in every matched record; 23 lack a local sequence match. Some sequences receive differing assignments among local samples. These results support broad consistency with the local IDTAXA/SILVA assignments but do not establish classifier identity or complete upstream provenance. Exported taxonomy was retained for the revised analyses; no classifications were silently replaced.'
picversions=' The separate completed PICRUSt2 2.6.2 rerun environment records EPA-NG 0.3.8, gappa 0.8.5, HMMER 3.1b2, castor 1.8.4, R 4.5.2, Python 3.9.23, NumPy 2.0.2, pandas 2.3.1 and SciPy 1.13.1. The bundled bacterial/archaeal reference files are identified by individual SHA-256 checksums in picrust_reference_checksums.tsv; a separate reference release is not inferred from the software version.'
ledger=[];reports=[]
for src,stem,kind in [('Acetaldehyde_manuscript_v3_CLEAN.docx','Acetaldehyde_manuscript_v4','main'),('Supporting_Information_microbes_revised_REVIEW.docx','Supporting_Information_v4','supp')]:
 path=D/'documents'/src
 with ZipFile(path) as z:files={n:z.read(n) for n in z.namelist()}
 base=accept(E.fromstring(files['word/document.xml']));clean=copy.deepcopy(base);ps=clean.xpath('//w:body//w:p',namespaces=NS);changes={}
 for i,p in enumerate(ps):
  s=current(p);new=s
  if kind=='main':
   if s.startswith('The exported ASV counts, representative sequences'):
    new=s.split('Archived raw-processing records')[0]+main_tail
   if s.startswith('2.5 Statistical analyses.'):
    new=s+' Software versions and evidence sources are provided in the Supporting Information and the complete version inventory. '+versions+' Functional prediction used a separate PICRUSt2 2.6.2 environment, whose dependencies and reference-file identifiers are reported in the Supporting Information.'
  else:
   if s.startswith('DNA processing provenance audit.'):new=provenance+taxtext
   if s.startswith('PICRUSt2 interpretation and provenance.'):new=s+picversions
   if s.startswith('Additional reproducibility tables:'):
    new=s.replace('historical raw-processing attribution remains unresolved.','the connection between local per-sample processing outputs and client_ps remains unresolved.')+' '+versions+' The complete software_versions_complete.tsv distinguishes run-recorded versions, installed-environment snapshots and unresolved historical versions; it includes available dependency inventories and SHA-256 identifiers for custom revision scripts. No complete 2022 dependency lock was located.'
  if new!=s:changes[i]=(s,new)
 if len(changes)!=(2 if kind=='main' else 3):raise RuntimeError(('Unexpected target count',kind,len(changes)))
 def replace(p,txt,tracked=False,old='',idx=0):
  rp=p.find('.//w:rPr',NS);rp=copy.deepcopy(rp) if rp is not None else None
  for c in list(p):
   if c.tag!=tag('pPr'):p.remove(c)
  def run(parent,text,deleted=False):
   rr=E.SubElement(parent,tag('r'))
   if rp is not None:rr.append(copy.deepcopy(rp))
   tt=E.SubElement(rr,tag('delText' if deleted else 't'));tt.set('{http://www.w3.org/XML/1998/namespace}space','preserve');tt.text=text
  if tracked:
   for n,text,num in [('del',old,idx*2),('ins',txt,idx*2+1)]:
    el=E.SubElement(p,tag(n),{tag('id'):str(num),tag('author'):author,tag('date'):stamp});run(el,text,n=='del')
  else:run(p,txt)
 tracked=copy.deepcopy(base);tps=tracked.xpath('//w:body//w:p',namespaces=NS)
 for i,(old,new) in changes.items():
  replace(ps[i],new);replace(tps[i],new,True,old,i+10000);ledger.append({'source':src,'paragraph':i,'before':old,'after':new})
 for suffix,root in [('CLEAN',clean),('TRACKED',tracked)]:
  ff=dict(files);ff['word/document.xml']=E.tostring(root,xml_declaration=True,encoding='UTF-8',standalone=True)
  if 'word/settings.xml' in ff:
   settings=E.fromstring(ff['word/settings.xml'])
   for el in settings.findall('w:trackRevisions',NS):settings.remove(el)
   if suffix=='TRACKED':E.SubElement(settings,tag('trackRevisions'))
   ff['word/settings.xml']=E.tostring(settings,xml_declaration=True,encoding='UTF-8',standalone=True)
  with ZipFile(D/'documents'/f'{stem}_{suffix}.docx','w',ZIP_DEFLATED) as z:
   for n,b in ff.items():z.writestr(n,b)
 # Validate accepted and rejected text, retaining all non-document payloads except settings.
 texts=lambda r:[current(p) for p in r.xpath('//w:body//w:p',namespaces=NS)]
 assert texts(accept(tracked))==texts(clean)
 rejected=copy.deepcopy(tracked)
 for x in list(rejected.xpath('//w:ins|//w:del',namespaces=NS)):
  par=x.getparent();idx=par.index(x)
  if x.tag==tag('del'):
   for c in list(x):
    for t in c.iter(tag('delText')):t.tag=tag('t')
    par.insert(idx,c);idx+=1
  par.remove(x)
 assert texts(rejected)==texts(base)
 for suffix in ['CLEAN','TRACKED']:
  with ZipFile(D/'documents'/f'{stem}_{suffix}.docx') as z:
   assert z.testzip() is None
   assert all(z.read(n)==b for n,b in files.items() if n not in ['word/document.xml','word/settings.xml'])
 reports.append({'source':src,'source_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'output_stem':stem,'changed_paragraphs':len(changes),'accept_matches_clean':True,'reject_restores_baseline':True,'other_package_parts_unchanged':True})
 (D/'audit'/f'{stem}_CLEAN.current.txt').write_text('\n'.join(texts(clean)))
(D/'audit/processing_v4_edit_ledger.json').write_text(json.dumps(ledger,indent=2,ensure_ascii=False))
(D/'audit/processing_v4_validation.json').write_text(json.dumps(reports,indent=2));print(json.dumps(reports,indent=2))
