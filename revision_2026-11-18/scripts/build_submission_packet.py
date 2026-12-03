from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
from lxml import etree as E
from difflib import SequenceMatcher
from datetime import datetime,timezone
import copy,json,re,hashlib,posixpath,csv,shutil,argparse
from publication_narrative import publication_text
parser=argparse.ArgumentParser(description='Build cumulative tracked and clean documents, preserving collaborator revisions.')
parser.add_argument('--source-revision',type=Path,default=Path('revision_2026-11-18'))
parser.add_argument('--packet-dir',type=Path)
parser.add_argument('--originals-dir',type=Path,default=Path('.'))
args=parser.parse_args()
D=args.source_revision;P=args.packet_dir or D/'submission_packet';ORIGINALS=args.originals_dir
W='http://schemas.openxmlformats.org/wordprocessingml/2006/main';R='http://schemas.openxmlformats.org/officeDocument/2006/relationships';REL='http://schemas.openxmlformats.org/package/2006/relationships';NS={'w':W,'r':R,'a':'http://schemas.openxmlformats.org/drawingml/2006/main'};AUTHOR='ASV revision';STAMP=datetime.now(timezone.utc).isoformat(timespec='seconds').replace('+00:00','Z')
def tag(n):return '{'+W+'}'+n
def xml(x):return E.tostring(x,xml_declaration=True,encoding='UTF-8',standalone=True)
def read(p):
 with ZipFile(p) as z:return {n:z.read(n) for n in z.namelist()}
def write(p,f):
 with ZipFile(p,'w',ZIP_DEFLATED) as z:
  for n,b in f.items():z.writestr(n,b)
def current(p):return ''.join(p.xpath('.//w:t[not(ancestor::w:del) and not(ancestor::w:moveFrom)]/text()',namespaces=NS))
def accept_original(root):
 root=copy.deepcopy(root)
 for x in list(root.iter()):
  if x.getparent() is None or E.QName(x).namespace!=W:continue
  n=E.QName(x).localname
  if n in ['del','moveFrom','moveFromRangeStart','moveFromRangeEnd','moveToRangeStart','moveToRangeEnd'] or n.endswith('PrChange'):x.getparent().remove(x)
  elif n in ['ins','moveTo']:
   par=x.getparent();i=par.index(x)
   for c in list(x):par.insert(i,c);i+=1
   par.remove(x)
 return root

def settext(p,s):
 for c in list(p):
  if c.tag!=tag('pPr'):p.remove(c)
 rr=E.SubElement(p,tag('r'));tt=E.SubElement(rr,tag('t'));tt.set('{http://www.w3.org/XML/1998/namespace}space','preserve');tt.text=s

def prepare(root,kind):
 source_name={'Main':'Acetaldhyderevtrackchangesv2.docx','Response':'Response to Reviewersv2.docx','Supplement':'Supporting Informationacetaldehydebiolv3.docx'}[kind]
 original=E.fromstring(read(ORIGINALS/source_name)['word/document.xml'])
 original_ps=original.xpath('//w:body//w:p',namespaces=NS)
 ps=root.xpath('//w:body//w:p',namespaces=NS)
 # Already-completed collaborator responses and non-ASV background/formatting stay as supplied.
 if kind=='Response':
  for i in [8,40,41,69,74,77]:settext(ps[i],current(original_ps[i]))
 if kind=='Main':
  for i in [50,350,358,452,470]:settext(ps[i],current(original_ps[i]))
  intro=current(original_ps[343]).split('Across the 62 samples')[0]
  if intro and not current(ps[343]).startswith(intro):settext(ps[343],intro+current(ps[343]))
 for p in root.xpath('//w:body//w:p',namespaces=NS):
  s=current(p);n=s
  if kind in ['Main','Supplement'] and n=='Acetaldehyde uptake and bacterial community patterns in a Southern California estuary':
   n='Acetaldehyde uptake in a Southern California estuary: correlation with microbial community structure'
  if kind=='Main':
   if n.startswith('Figure 5.'):
    n=n.replace('Sample identifiers permit cross-reference to Table S5 and the full metadata export.','Bars are labelled by collection date and grouped by site; Table S5 links the 62 uptake-matched samples to their sample identifiers.')
   n=n.replace('The source manuscript reports twice-daily acetaldehyde additions','The experiment used twice-daily acetaldehyde additions')
   n=n.replace('The available sequence records contain one profile per time point; technical replication and whether baseline sampling preceded the first addition require confirmation from the laboratory record.','The available sequence records contain one profile per time point. The exact baseline sampling order relative to the first addition is not documented.')
   n=n.replace('The horizontal axis uses reported elapsed days 0, 1, 2, and 5; timing remains to be confirmed against laboratory records.','The horizontal axis uses the author-reported elapsed days 0, 1, 2, and 5.')
  if kind=='Response':
   n=n.replace(' Revised line numbers will be finalized after pagination.','')
   n=n.replace('Sequence records show one profile per time point; technical replication and baseline sampling before the first addition require laboratory confirmation.','Sequence records show one profile per time point. The exact baseline sampling order relative to the first addition is not documented; we do not infer it from the sequence metadata.')
   n=n.replace('This supports summer/Site 1 sampling but does not independently establish the elapsed sampling or dosing times.','The authors report sampling on days 0, 1, 2 and 5.')
   n=n.replace('The manuscript-reported dose is 30–40 nmol L−1 twice daily; laboratory confirmation remains outstanding.','The author-reported dose is 30–40 nmol L−1 twice daily. These reported design details are used consistently in Methods 2.4 and Figure 9.')
   if n.startswith('Response: The downstream abundance/prevalence rule'):
    n='Response: The downstream abundance/prevalence rule and its order relative to organelle/bacterial restriction are specified in Section 2.3 and the Supporting Information; the filter ledger records each decision. The local processing records document Cutadapt 4.0, DADA2 1.22.0, VSEARCH 2.22.1 and IDTAXA (logged version 2.22.0), with SILVA SSU r138 and confidence threshold 50. The supplement gives the recorded quality, merging and chimera-removal settings. Exported counts exactly reproduce the saved client_ps object and are unchanged for retained ASVs during reconstruction. The connection from local per-sample outputs to that original object remains qualified. Exact-sequence comparisons show broad but incomplete taxonomy agreement; the taxonomic labels of the ASVs emphasized in the manuscript are supported at the ranks used. We retain the exported taxonomy and distinguish recorded methods from unverified upstream attribution.'
   if n.startswith('Response: We report the rerun R and package versions'):
    n='Response: Methods 2.5 and the Supporting Information report R 4.4.3; phyloseq 1.50.0; vegan 2.7-2; picante 1.8.2; ape 5.8-1; permute 0.9-8; nlme 3.1-168; Biostrings 2.74.1; ggplot2 4.0.0; and limma 3.62.1 for the historical-model audit. The measured-environment adjustments, cyclic shifts and bootstrap procedures use documented custom R code. We give formulas, resampling counts, seeds, BH correction families and software-session records. The separate PICRUSt2 2.6.2 rerun environment and its dependencies and reference checksums are documented separately from the 2022 read-processing versions. SSU-ALIGN/SSU-MASK 0.1.1 is supported by execution logs; the installed FastTree version is 2.1.11, with its historical run-version limitation stated.'
   if n.startswith('Editorial handoff:'):
    p.getparent().remove(p);continue
  if kind=='Supplement':
   n=n.replace('supplied as tab-delimited files in outputs/.','supplied as tab-delimited files in the submission packet tables/ directory.').replace('figures/Figure_S6_family_trajectories.pdf','figures/Figure_S6.pdf')
  if n.startswith('Figure 9.') or n.startswith('Figure S6.'):
   n+=' Red denotes an increase and grey a decrease in relative abundance from WT to T3; colour does not encode statistical significance.'
  n=publication_text(kind,n)
  if n!=s:settext(p,n)
 return root

def refresh_figure_images(files,root,kind):
 from PIL import Image
 import io
 mapping={'Main':{'rId14':'Figure_5_environmental_phyla','rId15':'Figure_6_Tide_Flow','rId16':'Figure_6_Site','rId17':'Figure_6_Season','rId18':'Figure_7_incubation_phyla','rId19':'Figure_8_incubation_orders','rId20':'Figure_9_descriptive_trajectories','rId21':'Figure_10_descriptive_CLR'},'Supplement':{'rId7':'Figure_S2_Tide_Flow_Observed','rId8':'Figure_S2_Tide_Flow_Shannon','rId9':'Figure_S2_Tide_Flow_Faith_PD','rId10':'Figure_S2_Site_Observed','rId11':'Figure_S2_Site_Shannon','rId12':'Figure_S2_Site_Faith_PD','rId13':'Figure_S2_Season_Observed','rId14':'Figure_S2_Season_Shannon','rId15':'Figure_S2_Season_Faith_PD','rId16':'Figure_S3_environmental_sensitivity','rId17':'Figure_S4_all_incubation','rId18':'Figure_S5_candidate_sensitivity','rIdRevisionFamily':'Figure_S6_family_trajectories'}}.get(kind,{})
 rel={r.get('Id'):r.get('Target') for r in E.fromstring(files['word/_rels/document.xml.rels'])}
 for rid,name in mapping.items():
  data=(D/'figures'/(name+'.png')).read_bytes();files[posixpath.normpath(posixpath.join('word',rel[rid]))]=data
  im=Image.open(io.BytesIO(data));iw,ih=im.size
  for blip in root.xpath('.//a:blip[@r:embed="'+rid+'"]',namespaces=NS):
   for draw in blip.xpath('ancestor::w:drawing',namespaces=NS):
    ext=draw.xpath('.//*[local-name()="extent"]',namespaces=NS);cx=min(int(ext[0].get('cx')),int(6.3*914400),int(7.5*914400*iw/ih));cy=int(cx*ih/iw)
    for e in draw.xpath('.//*[local-name()="extent"]|.//a:xfrm/a:ext',namespaces=NS):e.set('cx',str(cx));e.set('cy',str(cy))
 return root

def texts(root):return [current(p) for p in root.xpath('//w:body//w:p',namespaces=NS)]
reports=[];edits=[]
for original,finalname,kind in [('Acetaldhyderevtrackchangesv2.docx','Acetaldehyde_manuscript_v4_CLEAN.docx','Main'),('Response to Reviewersv2.docx','Response_to_Reviewers_v3_CLEAN.docx','Response'),('Supporting Informationacetaldehydebiolv3.docx','Supporting_Information_v4_CLEAN.docx','Supplement')]:
 source=read(ORIGINALS/original);files=read(D/'documents'/finalname);source_raw=E.fromstring(source['word/document.xml']);oldroot=accept_original(source_raw);final=prepare(accept_original(E.fromstring(files['word/document.xml'])),kind);final=refresh_figure_images(files,final,kind);root=copy.deepcopy(final);body=root.find('w:body',NS);oldbody=oldroot.find('w:body',NS)
 # New text inherits the source paragraph's typography, not the default document font.
 if kind in ['Main','Response']:
  oldps=oldroot.xpath('//w:body//w:p',namespaces=NS);newps=final.xpath('//w:body//w:p',namespaces=NS)
  for op,np in zip(oldps,newps):
   if current(op)==current(np):continue
   candidates=op.xpath('.//w:r[w:rPr/w:rFonts]',namespaces=NS)
   if not candidates:continue
   dominant=max(candidates,key=lambda r:len(current(r)));fontpr=dominant.find('w:rPr',NS)
   for nr in np.xpath('.//w:r',namespaces=NS):
    pr=nr.find('w:rPr',NS)
    if pr is None:pr=E.Element(tag('rPr'));nr.insert(0,pr)
    for name in ['rFonts','sz','szCs']:
     sourceprop=fontpr.find('w:'+name,NS)
     if sourceprop is not None:
      for prior in pr.findall('w:'+name,NS):pr.remove(prior)
      pr.append(copy.deepcopy(sourceprop))
  root=copy.deepcopy(final);body=root.find('w:body',NS)
 # Enforce the explicitly scoped main/response paragraph allowlists before tracking.
 allowed_main={19,25,28,41,43,46,48,293,301,302,305,307,314,317,318,321,325,327,328,330,333,336,343,349,353,354,355,356,357,361,430,444}
 allowed_response={4,5,6,15,16,23,24,25,26,27,28,31,34,58,60,71,76,83}
 if kind in ['Main','Response']:
  before=texts(oldroot);after=texts(final);assert len(before)==len(after)
  changed={i for i,(a,b) in enumerate(zip(before,after)) if a!=b}
  assert changed <= (allowed_main if kind=='Main' else allowed_response),(kind,'Out-of-scope edit',changed)
 rel=E.fromstring(files['word/_rels/document.xml.rels']);oldrel=E.fromstring(source['word/_rels/document.xml.rels']);oldmap={x.get('Id'):x for x in oldrel};newmap={x.get('Id'):x for x in rel};ct=E.fromstring(files['[Content_Types].xml']);sct=E.fromstring(source['[Content_Types].xml']);ctns='http://schemas.openxmlformats.org/package/2006/content-types'
 for x in sct:
  if E.QName(x).localname=='Default' and not any(y.get('Extension')==x.get('Extension') for y in ct):ct.append(copy.deepcopy(x))
 imported={};nextid=100000;shapeid=200000
 def revision(n):
  global nextid
  nextid+=1;return E.Element(tag(n),{tag('id'):str(nextid),tag('author'):AUTHOR,tag('date'):STAMP})
 def import_old(block):
  global shapeid
  b=copy.deepcopy(block)
  for el in b.iter():
   for key,value in list(el.attrib.items()):
    if key.startswith('{'+R+'}') and value in oldmap:
     if value not in imported:
      rr=copy.deepcopy(oldmap[value]);rid='rIdOriginal_'+value;rr.set('Id',rid)
      if rr.get('TargetMode')!='External':
       oldpath=posixpath.normpath(posixpath.join('word',rr.get('Target')));newpath='word/media/original_'+kind+'_'+Path(oldpath).name
       if not oldpath.startswith('word/media/'):raise RuntimeError(('Unexpected internal relation',oldpath))
       files[newpath]=source[oldpath];rr.set('Target',posixpath.relpath(newpath,'word'))
      rel.append(rr);imported[value]=rid
     el.set(key,imported[value])
   if E.QName(el).localname=='docPr':shapeid+=1;el.set('id',str(shapeid))
  return b
 def pic_hashes(block,rm,pkg):
  vals=[]
  for e in block.xpath('.//a:blip',namespaces=NS):
   rid=e.get('{'+R+'}embed')
   if rid:vals.append(hashlib.sha256(pkg[posixpath.normpath(posixpath.join('word',rm[rid].get('Target')))]).hexdigest())
  return vals
 def sig(block,rm,pkg):return (E.QName(block).localname,current(block),tuple(pic_hashes(block,rm,pkg)))
 ob=[x for x in oldbody if x.tag!=tag('sectPr')];nb=[x for x in body if x.tag!=tag('sectPr')];os=[sig(x,oldmap,source) for x in ob];ns=[sig(x,newmap,files) for x in nb]
 raw_blocks=[x for x in source_raw.find('w:body',NS) if x.tag!=tag('sectPr')]
 assert len(raw_blocks)==len(ob),'Original block mapping changed'
 raw_by_id={id(x):y for x,y in zip(ob,raw_blocks)}
 def mark_contents(block,kind):
  for p in block.xpath('.//w:p',namespaces=NS) if block.tag!=tag('p') else [block]:
   # Drawing/text runs retain existing styling and image metadata.
   for rr in list(p):
    if rr.tag==tag('pPr'):continue
    p.remove(rr);wrapper=revision(kind)
    if kind=='del':
     for tt in rr.iter(tag('t')):
      # Do not alter the collaborator's original tracked payload.
      if not tt.xpath('ancestor::*[@w:author]',namespaces=NS):tt.tag=tag('delText')
    wrapper.append(rr);p.append(wrapper)
  return block
 def mark_block(block,kind,old=False):
  b=import_old(raw_by_id.get(id(block),block)) if old else copy.deepcopy(block)
  mark_contents(b,kind)
  if b.tag==tag('p'):
   pr=b.find('w:pPr',NS)
   if pr is None:pr=E.Element(tag('pPr'));b.insert(0,pr)
   rp=pr.find('w:rPr',NS)
   if rp is None:rp=E.SubElement(pr,tag('rPr'))
   rp.append(revision(kind))
  elif b.tag==tag('tbl'):
   for tr in b.findall('w:tr',NS):
    pr=tr.find('w:trPr',NS)
    if pr is None:pr=E.Element(tag('trPr'));tr.insert(0,pr)
    pr.append(revision(kind))
  else:raise RuntimeError(('Unhandled block',b.tag))
  return b
 def diff_para(a,b):
  p=copy.deepcopy(b);old=current(a);new=current(b)
  if raw_by_id[id(a)].xpath('.//*[@w:author]',namespaces=NS):return [mark_block(a,'del',True),mark_block(b,'ins')]
  # Retain exact markup for unchanged text and replace drawings as tracked blocks if needed.
  if old==new and not pic_hashes(a,oldmap,source)==pic_hashes(b,newmap,files):return [mark_block(a,'del',True),mark_block(b,'ins')]
  if a.xpath('.//w:drawing',namespaces=NS) or b.xpath('.//w:drawing',namespaces=NS):return [mark_block(a,'del',True),mark_block(b,'ins')]
  rp=b.find('.//w:rPr',NS)
  for c in list(p):
   if c.tag!=tag('pPr'):p.remove(c)
  def emit(kind,text):
   if not text:return
   rr=E.Element(tag('r'))
   if rp is not None:rr.append(copy.deepcopy(rp))
   tt=E.SubElement(rr,tag('delText' if kind=='del' else 't'));tt.set('{http://www.w3.org/XML/1998/namespace}space','preserve');tt.text=text
   if kind=='equal':p.append(rr)
   else:w=revision(kind);w.append(rr);p.append(w)
  # Sentence-level diff avoids interleaved word salad in major rewrites.
  aa=re.split(r'(?<=[.!?])(?=\s+[A-Z])',old);bb=re.split(r'(?<=[.!?])(?=\s+[A-Z])',new)
  for op,i,j,k,l in SequenceMatcher(None,aa,bb,autojunk=False).get_opcodes():
   bef=''.join(aa[i:j]);aft=''.join(bb[k:l])
   if op=='equal':emit('equal',aft)
   elif op=='replace' and j-i==l-k==1 and SequenceMatcher(None,bef,aft,autojunk=False).ratio()>.72:
    wa=re.findall(r'\s+|\w+|[^\w\s]',bef);wb=re.findall(r'\s+|\w+|[^\w\s]',aft)
    for co,u,v,x,y in SequenceMatcher(None,wa,wb,autojunk=False).get_opcodes():
     if co=='equal':emit('equal',''.join(wb[x:y]))
     else:emit('del',''.join(wa[u:v]));emit('ins',''.join(wb[x:y]))
   else:emit('del',bef);emit('ins',aft)
  return [p]
 newblocks=[]
 for op,i,j,k,l in SequenceMatcher(None,os,ns,autojunk=False).get_opcodes():
  if op=='equal':newblocks.extend(import_old(raw_by_id[id(x)]) for x in ob[i:j]);continue
  edits.append({'document':kind,'old_blocks':[i,j],'new_blocks':[k,l],'before':[current(x) for x in ob[i:j]],'after':[current(x) for x in nb[k:l]]})
  # Pair like-for-like text paragraphs in equal-size replacement blocks.
  if op=='replace' and j-i==l-k:
   for a,b in zip(ob[i:j],nb[k:l]):
    if a.tag==b.tag==tag('p'):newblocks.extend(diff_para(a,b))
    else:newblocks.extend([mark_block(a,'del',True),mark_block(b,'ins')])
  else:
   newblocks.extend(mark_block(x,'del',True) for x in ob[i:j]);newblocks.extend(mark_block(x,'ins') for x in nb[k:l])
 section=copy.deepcopy(body.find('w:sectPr',NS))
 for x in list(body):body.remove(x)
 for x in newblocks:body.append(x)
 if section is not None:body.append(section)
 def resolve(doc,accept):
  z=copy.deepcopy(doc)
  for tr in list(z.xpath('//w:tr',namespaces=NS)):
   typ='del' if accept else 'ins'
   if tr.xpath('./w:trPr/w:'+typ+'[@w:author="'+AUTHOR+'"]',namespaces=NS):tr.getparent().remove(tr)
  for tb in list(z.xpath('//w:tbl',namespaces=NS)):
   if not tb.findall('w:tr',NS):tb.getparent().remove(tb)
  for p in list(z.xpath('//w:p',namespaces=NS)):
   typ='del' if accept else 'ins'
   if p.xpath('./w:pPr/w:rPr/w:'+typ+'[@w:author="'+AUTHOR+'"]',namespaces=NS):p.getparent().remove(p)
  for x in list(z.xpath('//w:ins[@w:author="'+AUTHOR+'"]|//w:del[@w:author="'+AUTHOR+'"]',namespaces=NS)):
   if x.getparent() is None:continue
   par=x.getparent();i=par.index(x);keep=(x.tag==tag('ins'))==accept
   if keep:
    for c in list(x):
     if not accept:
      for t in c.iter(tag('delText')):
       if not t.xpath('ancestor::*[@w:author and @w:author!="'+AUTHOR+'"]',namespaces=NS):t.tag=tag('t')
     par.insert(i,c);i+=1
   par.remove(x)
  return z
 accepted=accept_original(resolve(root,True));rejected=accept_original(resolve(root,False))
 assert texts(accepted)==texts(final),(kind,'accept text mismatch')
 assert texts(rejected)==texts(oldroot),(kind,'reject text mismatch')
 rm={x.get('Id'):x for x in rel}
 assert pic_hashes(accepted,rm,files)==pic_hashes(final,newmap,files),(kind,'accept images')
 assert pic_hashes(rejected,rm,files)==pic_hashes(oldroot,oldmap,source),(kind,'reject images')
 from collections import Counter
 def revision_payload(x):
  return (x.tag,tuple(sorted(x.attrib.items())),x.text,tuple(revision_payload(c) for c in x))
 def collaborator_records(doc):
  return Counter(revision_payload(x) for x in doc.xpath('//*[@w:author]',namespaces=NS) if x.get(tag('author'))!=AUTHOR)
 expected_records=collaborator_records(source_raw);actual_records=collaborator_records(root)
 assert expected_records==actual_records,(kind,'Collaborator revision records changed',expected_records-actual_records,actual_records-expected_records)
 settings=E.fromstring(files['word/settings.xml'])
 for n in ['trackRevisions','revisionView']:
  for x in settings.findall('w:'+n,NS):settings.remove(x)
 E.SubElement(settings,tag('trackRevisions'),{tag('val'):'true'});E.SubElement(settings,tag('revisionView'),{tag('markup'):'true',tag('insDel'):'true'})
 files['word/settings.xml']=xml(settings);files['word/document.xml']=xml(root);files['word/_rels/document.xml.rels']=xml(rel);files['[Content_Types].xml']=xml(ct)
 write(P/'documents'/f'{kind}_FINAL_TRACKED.docx',files)
 cf=dict(files);cf['word/document.xml']=xml(final);settings.find('w:trackRevisions',NS).set(tag('val'),'false');settings.find('w:revisionView',NS).set(tag('markup'),'false');cf['word/settings.xml']=xml(settings);write(P/'documents'/f'{kind}_FINAL_CLEAN.docx',cf)
 (P/'review_notes'/f'{kind}_final_text.txt').write_text('\n'.join(texts(final)))
 reports.append({'document':kind,'baseline':original,'baseline_current_text':'Original current text used for comparison; ALL collaborator revision records retained in tracked file','collaborator_revision_records_preserved':sum(expected_records.values()),'collaborator_revision_payloads_verified':True,'baseline_sha256':hashlib.sha256((ORIGINALS/original).read_bytes()).hexdigest(),'new_revision_elements':len(root.xpath('//w:ins|//w:del',namespaces=NS)),'accept_text':True,'reject_text':True,'accept_figures':True,'reject_figures':True})
(P/'review_notes/cumulative_tracking_validation.json').write_text(json.dumps(reports,indent=2));(P/'review_notes/cumulative_edit_ledger.json').write_text(json.dumps(edits,indent=2,ensure_ascii=False));print(json.dumps(reports,indent=2))
