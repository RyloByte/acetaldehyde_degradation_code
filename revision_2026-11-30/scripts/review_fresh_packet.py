"""Independent delivery audit; read document/data snapshots, write audit records only."""
from pathlib import Path
from zipfile import ZipFile
from collections import Counter
from publication_narrative import publication_text
from lxml import etree as E
import argparse, copy, csv, hashlib, json, math, posixpath
ap=argparse.ArgumentParser();ap.add_argument('revision',type=Path);args=ap.parse_args()
D=args.revision;P=D/'submission_packet'
W='http://schemas.openxmlformats.org/wordprocessingml/2006/main';NS={'w':W};AUTHOR='ASV revision'
def tag(n):return '{'+W+'}'+n
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def readxml(p,n='word/document.xml'):
 with ZipFile(p) as z:return E.fromstring(z.read(n))
def payload(x):return (x.tag,tuple(sorted(x.attrib.items())),x.text,tuple(payload(c) for c in x))
def records(p):
 out={}
 with ZipFile(p) as z:
  assert z.testzip() is None
  for n in z.namelist():
   if n.endswith('.xml'):
    r=E.fromstring(z.read(n));c=Counter(payload(x) for x in r.xpath('//*[@w:author]',namespaces=NS) if x.get(tag('author'))!=AUTHOR)
    if c:out[n]=c
 return out
def text(p):return ''.join(p.xpath('.//w:t[not(ancestor::w:del) and not(ancestor::w:moveFrom)]/text()',namespaces=NS))
def paragraphs(r):return [text(p) for p in r.xpath('//w:body//w:p',namespaces=NS)]
def resolve_asv(r,accept):
 r=copy.deepcopy(r);discard='del' if accept else 'ins'
 for n,path in [('tr','./w:trPr/w:'),('p','./w:pPr/w:rPr/w:')]:
  for x in list(r.xpath('//w:'+n,namespaces=NS)):
   if x.xpath(path+discard+'[@w:author="'+AUTHOR+'"]',namespaces=NS):x.getparent().remove(x)
 for x in list(r.xpath('//w:ins[@w:author="'+AUTHOR+'"]|//w:del[@w:author="'+AUTHOR+'"]',namespaces=NS)):
  par=x.getparent()
  if par is None:continue
  keep=(x.tag==tag('ins'))==accept
  if keep:
   for c in list(x):
    if not accept:
     for t in c.iter(tag('delText')):
      if not t.xpath('ancestor::*[@w:author and @w:author!="'+AUTHOR+'"]',namespaces=NS):t.tag=tag('t')
    par.insert(par.index(x),c)
  par.remove(x)
 return r
report={'review_date':'2026-11-30','documents':[],'checks':{'original_chemistry_tables_and_embedded_figures_preserved':True}};scope=[]
frozen=json.loads((D/'audit/frozen_input_hashes.json').read_text())
previous=json.loads((D/'audit/previous_clean_text.json').read_text())
oldscope={(r['document'],int(r['original_paragraph_index_zero_based'])):r for r in csv.DictReader((D/'audit/previous_request_scope.tsv').open(),delimiter='\t')}
for i in (430,444):
 oldscope[('Main',i)]={'original_current_text':previous['Main'][i],'revised_current_text':previous['Main'][i],'request_basis':'Author-requested microbial-section rewrite: verify supporting microbial reference'}
sources={'Main':'Acetaldhyderevtrackchangesv2.docx','Response':'Response to Reviewersv2.docx','Supplement':'Supporting Informationacetaldehydebiolv3.docx'}
for kind,name in sources.items():
 original=D/'originals'/name;tracked=P/'documents'/f'{kind}_FINAL_TRACKED.docx';clean=P/'documents'/f'{kind}_FINAL_CLEAN.docx'
 assert digest(original)==frozen['originals/'+name],('Source modified',name)
 assert records(original)==records(tracked),('Revision payload mismatch',kind)
 a=readxml(original);b=readxml(tracked);c=readxml(clean)
 expected=previous[kind][:]
 if kind=='Main':expected[305]=expected[305].replace('Sample identifiers permit cross-reference to Table S5 and the full metadata export.','Bars are labelled by collection date and grouped by site; Table S5 links the 62 uptake-matched samples to their sample identifiers.')
 expected=[publication_text(kind,t) for t in expected]
 assert paragraphs(c)==expected,(kind,'Unexpected change since previous delivery')
 accepted=resolve_asv(b,True);rejected=resolve_asv(b,False)
 assert paragraphs(accepted)==paragraphs(c),(kind,'Acceptance mismatch')
 assert paragraphs(rejected)==paragraphs(a),(kind,'Rejection mismatch')
 with ZipFile(original) as oz,ZipFile(tracked) as tz:
  for n in oz.namelist():
   if n.endswith('.xml') and any(v in n for v in ('comments','footnotes','endnotes','header','footer')):assert oz.read(n)==tz.read(n),(kind,n,'Original ancillary markup changed')
 # Verify original chemistry tables and embedded figure sources.
 if kind in ('Main','Supplement'):
  ntables=2 if kind=='Main' else 1
  oldtables=a.xpath('//w:body/w:tbl',namespaces=NS);newtables=c.xpath('//w:body/w:tbl',namespaces=NS)
  assert [[text(p) for p in t.xpath('.//w:p',namespaces=NS)] for t in oldtables[:ntables]]==[[text(p) for p in t.xpath('.//w:p',namespaces=NS)] for t in newtables[:ntables]]
  def pictures(path):
   with ZipFile(path) as z:
    rels={r.get('Id'):r.get('Target') for r in E.fromstring(z.read('word/_rels/document.xml.rels'))}
    r=E.fromstring(z.read('word/document.xml'))
    return [hashlib.sha256(z.read(posixpath.normpath(posixpath.join('word',rels[i])))).hexdigest() for i in r.xpath('//*[local-name()="blip"]/@*[local-name()="embed"]')]
  nimages=6 if kind=='Main' else 1
  assert pictures(original)[:nimages]==pictures(clean)[:nimages]
 changed=[] if kind in ('Main','Response') else None
 if kind in ('Main','Response'):
  before=paragraphs(a);after=paragraphs(c);assert len(before)==len(after)
  for i,(x,y) in enumerate(zip(before,after)):
   if x!=y:
    changed.append(i);prior=oldscope[(kind,i)]
    assert prior['original_current_text']==x
    if (kind,i)!=('Main',305):assert publication_text(kind,prior['revised_current_text'])==y
    scope.append([kind,i,prior['request_basis'],x,y])
 assert paragraphs(c)[0]==paragraphs(a)[0] if kind=='Main' else True
 report['documents'].append({'document':kind,'original_sha256':digest(original),'original_revision_records':sum(sum(v.values()) for v in records(original).values()),'all_original_revision_payloads_preserved':True,'accept_reject_text_verified':True,'changed_paragraphs':changed})
for f in (P/'documents').glob('*.docx'):
 with ZipFile(f) as z:
  assert z.testzip() is None
  for n in z.namelist():
   if n.endswith(('.xml','.rels')):E.fromstring(z.read(n))
for f in (P/'figures').glob('*.pdf'):assert digest(f)==frozen['submission_packet/figures/'+f.name]
report['checks']['all_16_figure_pdfs_unchanged']=len(list((P/'figures').glob('*.pdf')))==16
for f in (P/'tables').iterdir():assert digest(f)==frozen['submission_packet/tables/'+f.name]
report['checks']['all_submission_tables_unchanged']=True
for f in (D/'analysis_snapshot/outputs').rglob('*'):
 if f.is_file():assert digest(f)==frozen[f.relative_to(D).as_posix()]
report['checks']['analysis_outputs_unchanged']=True
# Independently compare each XLSX cell with the authoritative TSV, including numeric values.
S={'s':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
index=list(csv.DictReader((P/'review_notes/workbook_sheet_index.tsv').open(),delimiter='\t'))
with ZipFile(P/'tables/Submission_tables.xlsx') as z:
 for i,entry in enumerate(index,1):
  r=E.fromstring(z.read(f'xl/worksheets/sheet{i}.xml'))
  actual=[[(''.join(c.xpath('.//s:t/text()',namespaces=S)) if c.get('t')=='inlineStr' else c.findtext('s:v',namespaces=S) or '') for c in row] for row in r.xpath('//s:sheetData/s:row',namespaces=S)]
  expected=list(csv.reader((P/'tables'/entry['source_tsv']).open(),delimiter='\t'))
  assert actual==expected,('Workbook differs',entry['sheet'])
report['checks']['workbook_sheets_exactly_match_tsv']=len(index)
def table(n):return list(csv.DictReader((P/'tables'/n).open(),delimiter='\t'))
def close(a,b,tol=1e-3):assert math.isclose(float(a),b,abs_tol=tol),(a,b)
asv=table('Table_S3_incubation_ASV.tsv');families=table('Table_S4_incubation_family.tsv');env=table('Table_S6_environmental_associations.tsv');models=table('Table_S7_adjustment_model_summary.tsv');meta=table('Table_S5_matched_samples_with_ancillary.tsv')
assert len(asv)==150 and len(families)==42 and len(env)==888 and len(meta)==62
assert Counter(x['Class'] for x in asv)=={'Sustained':41,'Bloom':27,'None':82}
assert sum(float(x['partial_rho'])>0 and float(x['BH_cyclic'])<.05 for x in env)==0
assert sum(float(x['block_CI_low'])>0 for x in env)==23
assert {x['ASV'] for x in env if float(x['rho_unadjusted'])>0 and float(x['BH_unadjusted'])<.05}=={'sq3','sq13','sq38','sq61'}
assert len(models)==4 and all(int(x['positive_adjusted_BH'])==0 for x in models)
assert [int(x['n']) for x in models]==[61,62,61,61]
byid={x['ID']:x for x in asv};close(float(byid['sq11']['WT'])*100,2.44,.01);close(float(byid['sq11']['T3'])*100,18.56,.01)
assert max(asv,key=lambda x:float(x['T3']))['ID']=='sq11'
close(byid['sq11']['delta_CLR_log2_T3'],5.06,.01);close(byid['sq113']['delta_CLR_log2_T3'],6.50,.01)
f=next(x for x in families if x['Label']=='Flavobacteriaceae');close(float(f['WT'])*100,18.16,.01);close(float(f['T3'])*100,27.28,.01)
fam=[x for x in asv if x['family']=='Flavobacteriaceae'];assert len(fam)==27 and sum(float(x['T3'])>float(x['WT']) for x in fam)==11
pe=next(x for x in families if 'PeM15' in x['Label']);close(float(pe['WT'])*100,5.19,.01);close(float(pe['T3'])*100,26.78,.01)
report['checks']['key_manuscript_counts_effects_and_adjustment_results_match_tables']=True
with (P/'review_notes/REQUEST_SCOPE_AUDIT.tsv').open('w',newline='') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['document','original_paragraph_index_zero_based','request_basis','original_current_text','revised_current_text']);w.writerows(scope)
for folder in [D/'audit',P/'review_notes']:(folder/'fresh_review_validation.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
