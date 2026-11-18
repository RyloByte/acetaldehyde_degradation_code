"""Build native Word text/figure revisions against the current text of the original v2 files.
Existing coauthor revisions in untouched content are preserved. New revisions use author
'Codex microbial revision'. Accept/reject validation concerns this new author only.
"""
from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
from lxml import etree as E
from difflib import SequenceMatcher
from datetime import datetime,timezone
import copy,json,re,hashlib,posixpath
D=Path('revision_2026-11-18');W='http://schemas.openxmlformats.org/wordprocessingml/2006/main';R='http://schemas.openxmlformats.org/officeDocument/2006/relationships';REL='http://schemas.openxmlformats.org/package/2006/relationships';NS={'w':W,'r':R,'a':'http://schemas.openxmlformats.org/drawingml/2006/main'}
AUTHOR='Codex microbial revision';STAMP=datetime.now(timezone.utc).isoformat(timespec='seconds').replace('+00:00','Z')
ledger=json.loads((D/'audit/edit_ledger.json').read_text());reports=[]
def tag(s):return '{'+W+'}'+s
def current(p):return ''.join(p.xpath('.//w:t[not(ancestor::w:del) and not(ancestor::w:moveFrom)]/text()',namespaces=NS))
def texts(root):return [current(p) for p in root.xpath('//w:body//w:p',namespaces=NS)]
def read(p):
 with ZipFile(p) as z:return {n:z.read(n) for n in z.namelist()}
def write(p,files):
 with ZipFile(p,'w',ZIP_DEFLATED) as z:
  for n,b in files.items():z.writestr(n,b)
def xml(r):return E.tostring(r,xml_declaration=True,encoding='UTF-8',standalone=True)
def unwrap(x):
 par=x.getparent();i=par.index(x)
 for c in list(x):par.insert(i,c);i+=1
 par.remove(x)
def resolve_new(root,accept):
 root=copy.deepcopy(root)
 # Entire appended paragraphs are marked at their paragraph mark as well as in their runs.
 if not accept:
  for p in list(root.xpath('//w:p[w:pPr/w:rPr/w:ins[@w:author="'+AUTHOR+'"]]',namespaces=NS)):
   p.getparent().remove(p)
 for x in list(root.xpath('//*[@w:author="'+AUTHOR+'"]',namespaces=NS)):
  if x.getparent() is None:continue
  typ=E.QName(x).localname
  if typ not in ['ins','del']:continue
  if (typ=='ins')==accept:unwrap(x)
  else:
   if typ=='del':
    # Deletion text becomes ordinary text when rejecting the revision.
    pass
   x.getparent().remove(x)
 # When rejecting, deletions were unwrapped above; restore their text node type.
 if not accept:
  for t in root.xpath('//w:delText[not(ancestor::w:del)]',namespaces=NS):t.tag=tag('t')
 return root

def accept_all(root):
 root=copy.deepcopy(root)
 for x in list(root.iter()):
  if x.getparent() is None:continue
  name=E.QName(x).localname
  if E.QName(x).namespace!=W:continue
  if name in ['del','moveFrom'] or name.endswith('PrChange') or name in ['moveFromRangeStart','moveFromRangeEnd','moveToRangeStart','moveToRangeEnd']:
   x.getparent().remove(x)
  elif name in ['ins','moveTo']:unwrap(x)
 return root

for original,review,stem in [
 ('Acetaldhyderevtrackchangesv2.docx','Acetaldehyde_manuscript_microbes_revised_REVIEW.docx','Acetaldehyde_manuscript_v3'),
 ('Response to Reviewersv2.docx','Response_to_Reviewers_microbes_revised_REVIEW.docx','Response_to_Reviewers_v3')]:
 source=read(Path(original));files=read(D/'documents'/review);baseline=E.fromstring(source['word/document.xml']);final=E.fromstring(files['word/document.xml']);root=copy.deepcopy(final)
 ps=root.xpath('//w:body//w:p',namespaces=NS);oldps=baseline.xpath('//w:body//w:p',namespaces=NS)
 ids=[int(x) for x in root.xpath('//@w:id',namespaces=NS) if str(x).isdigit()];nextid=max(ids+[0])+1
 shapeids=[int(x) for x in root.xpath('//*[local-name()="docPr"]/@id') if str(x).isdigit()];nextshape=max(shapeids+[0])+1
 def revision(kind):
  global nextid
  x=E.Element(tag(kind),{tag('id'):str(nextid),tag('author'):AUTHOR,tag('date'):STAMP});nextid+=1;return x
 def run(text,deleted=False):
  r=E.Element(tag('r'));t=E.SubElement(r,tag('delText' if deleted else 't'));t.set('{http://www.w3.org/XML/1998/namespace}space','preserve');t.text=text;return r
 changed={int(x['paragraph_index']) for x in ledger if x['document']==original and 'paragraph_index' in x}
 for i in sorted(changed):
  p=ps[i];old=current(oldps[i]);new=current(p)
  if old==new:continue
  for child in list(p):
   if child.tag!=tag('pPr'):p.remove(child)
  # Keep substantial rewrites in coherent sentence blocks; show fine word changes only for close matches.
  a=re.split(r'(?<=[.!?])(?=\s+[A-Z])',old);b=re.split(r'(?<=[.!?])(?=\s+[A-Z])',new)
  def emit(op,before,after):
   if op=='equal':p.append(run(after))
   else:
    if before:x=revision('del');x.append(run(before,True));p.append(x)
    if after:x=revision('ins');x.append(run(after));p.append(x)
  for op,i1,i2,j1,j2 in SequenceMatcher(None,a,b,autojunk=False).get_opcodes():
   before=''.join(a[i1:i2]);after=''.join(b[j1:j2])
   if op=='replace' and i2-i1==j2-j1==1 and SequenceMatcher(None,before,after,autojunk=False).ratio()>=.72:
    aa=re.findall(r'\s+|\w+|[^\w\s]',before);bb=re.findall(r'\s+|\w+|[^\w\s]',after)
    for code,u,v,x,y in SequenceMatcher(None,aa,bb,autojunk=False).get_opcodes():emit(code,''.join(aa[u:v]),''.join(bb[x:y]))
   else:emit(op,before,after)
 # Appended response editorial handoff: mark its text and paragraph mark as inserted.
 for p in ps[len(oldps):]:
  if not current(p):continue
  children=[c for c in list(p) if c.tag!=tag('pPr')]
  ins=revision('ins')
  for c in children:p.remove(c);ins.append(c)
  p.append(ins);pr=p.find('w:pPr',NS)
  if pr is None:pr=E.Element(tag('pPr'));p.insert(0,pr)
  rp=pr.find('w:rPr',NS)
  if rp is None:rp=E.SubElement(pr,tag('rPr'))
  rp.append(revision('ins'))
 # Track figure replacements with original and revised drawings and distinct relationships.
 rel=E.fromstring(files['word/_rels/document.xml.rels']);srel=E.fromstring(source['word/_rels/document.xml.rels']);targets={x.get('Id'):x.get('Target') for x in srel}
 image_changes=[x for x in ledger if x['document']==original and 'image_relationship' in x]
 for entry in image_changes:
  rid=entry['image_relationship'];oldrid='rIdTrackedOriginal'+rid
  E.SubElement(rel,'{'+REL+'}Relationship',Id=oldrid,Type=R+'/image',Target=targets[rid])
  oldblips=baseline.xpath('//a:blip[@r:embed="'+rid+'"]',namespaces=NS);newblips=root.xpath('//a:blip[@r:embed="'+rid+'"]',namespaces=NS);assert len(oldblips)==len(newblips)
  for ob,nb in zip(oldblips,newblips):
   oldrun=copy.deepcopy(ob.xpath('ancestor::w:r',namespaces=NS)[-1]);newrun=nb.xpath('ancestor::w:r',namespaces=NS)[-1];par=newrun.getparent();at=par.index(newrun)
   for b in oldrun.xpath('.//a:blip',namespaces=NS):
    if b.get('{'+R+'}embed')==rid:b.set('{'+R+'}embed',oldrid)
   for shape in oldrun.xpath('.//*[local-name()="docPr"]'):shape.set('id',str(nextshape));nextshape+=1
   deletion=revision('del');deletion.append(oldrun);insertion=revision('ins');par.remove(newrun);insertion.append(newrun);par.insert(at,deletion);par.insert(at+1,insertion)
 files['word/_rels/document.xml.rels']=xml(rel)
 # Enable ongoing Word tracking and show markup. Existing coauthor changes stay intact.
 settings=E.fromstring(files['word/settings.xml'])
 for name in ['trackRevisions','revisionView']:
  x=settings.find('w:'+name,NS)
  if x is None:x=E.SubElement(settings,tag(name))
  if name=='trackRevisions':x.set(tag('val'),'true')
  else:
   for k in ['markup','insDel','formatting']:x.set(tag(k),'true')
 files['word/settings.xml']=xml(settings);files['word/document.xml']=xml(root)
 accepted=resolve_new(root,True);rejected=resolve_new(root,False)
 assert texts(accepted)==texts(final),'Accepting new changes must reproduce the revised text'
 assert texts(rejected)==texts(baseline),'Rejecting new changes must reproduce original v2 current text'
 def image_hashes(doc,relationships,package):
  rm={x.get('Id'):x.get('Target') for x in relationships};vals=[]
  for b in doc.xpath('//a:blip[not(ancestor::w:del) and not(ancestor::w:moveFrom)]',namespaces=NS):
   rid=b.get('{'+R+'}embed')
   if rid:
    path=posixpath.normpath(posixpath.join('word',rm[rid]));vals.append(hashlib.sha256(package[path]).hexdigest())
  return vals
 assert image_hashes(accepted,rel,files)==image_hashes(final,E.fromstring(read(D/'documents'/review)['word/_rels/document.xml.rels']),files)
 assert image_hashes(rejected,rel,files)==image_hashes(baseline,srel,source)
 newids=root.xpath('//*[@w:author="'+AUTHOR+'"]/@w:id',namespaces=NS);assert len(newids)==len(set(newids))
 tracked=D/'documents'/f'{stem}_TRACKED.docx';write(tracked,files)
 # Read-only viewing companion with all old/new changes accepted; the tracked file retains them.
 clean=files.copy();clean['word/document.xml']=xml(accept_all(root));cs=copy.deepcopy(settings)
 cs.find('w:trackRevisions',NS).set(tag('val'),'false');cs.find('w:revisionView',NS).set(tag('markup'),'false');clean['word/settings.xml']=xml(cs)
 assert texts(E.fromstring(clean['word/document.xml']))==texts(final)
 write(D/'documents'/f'{stem}_CLEAN.docx',clean)
 reports.append({'baseline':original,'tracked':str(tracked),'author':AUTHOR,'new_revision_elements':len(newids),'changed_text_paragraphs':len(changed),'tracked_figures':len(image_changes),'accept_new_text_matches_revised':True,'reject_new_text_matches_original_current':True,'accept_new_images_match_revised':True,'reject_new_images_match_original':True,'existing_untouched_coauthor_revisions':'preserved','primary_threshold':'BH < 0.05; no 0.05–0.10 reporting band'})
(D/'audit/tracked_revision_validation.json').write_text(json.dumps(reports,indent=2));print(json.dumps(reports,indent=2))
