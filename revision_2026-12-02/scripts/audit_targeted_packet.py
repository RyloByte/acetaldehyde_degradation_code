"""Independently verify original revision payloads, edit scope and frozen results."""
from pathlib import Path
from zipfile import ZipFile
from lxml import etree as E
from collections import Counter
from difflib import SequenceMatcher
import copy,csv,hashlib,json,posixpath,subprocess
D=Path('revision_2026-12-02');P=D/'submission_packet'
W='http://schemas.openxmlformats.org/wordprocessingml/2006/main';NS={'w':W};AUTHOR='Ryan'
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
def resolve(r,accept):
    r=copy.deepcopy(r);discard='del' if accept else 'ins'
    for n,path in [('tr','./w:trPr/w:'),('p','./w:pPr/w:rPr/w:')]:
        for x in list(r.xpath('//w:'+n,namespaces=NS)):
            if x.xpath(path+discard+'[@w:author="Ryan"]',namespaces=NS):x.getparent().remove(x)
    for x in list(r.xpath('//w:ins[@w:author="Ryan"]|//w:del[@w:author="Ryan"]',namespaces=NS)):
        par=x.getparent()
        if par is None:continue
        if (x.tag==tag('ins'))==accept:
            for c in list(x):
                if not accept:
                    for t in c.iter(tag('delText')):
                        if not t.xpath('ancestor::*[@w:author and @w:author!="Ryan"]',namespaces=NS):t.tag=tag('t')
                par.insert(par.index(x),c)
        par.remove(x)
    return r
sources={'Main':'Acetaldhyderevtrackchangesv2.docx','Response':'Response to Reviewersv2.docx','Supplement':'Supporting Informationacetaldehydebiolv3.docx'}
ledger=json.loads((D/'audit/targeted_substitutions.json').read_text())
scope={(r['document'],r['paragraph']) for r in ledger};report={'date':'2026-12-02','new_revision_author':AUTHOR,'documents':[]};changes=[]
for kind,name in sources.items():
    original=D/'originals'/name;tracked=P/'documents'/f'{kind}_FINAL_TRACKED.docx';clean=P/'documents'/f'{kind}_FINAL_CLEAN.docx'
    assert digest(original)==digest(Path(name)),('Original source changed',name)
    assert records(original)==records(tracked),('Original revision payload changed',kind)
    a=readxml(original);b=readxml(tracked);c=readxml(clean)
    assert paragraphs(resolve(b,True))==paragraphs(c),(kind,'Accept Ryan failed')
    assert paragraphs(resolve(b,False))==paragraphs(a),(kind,'Reject Ryan failed')
    authors=Counter(x.get(tag('author')) for x in b.xpath('//*[@w:author]',namespaces=NS))
    assert set(authors)<=({'Ryan'}|{x.get(tag('author')) for x in a.xpath('//*[@w:author]',namespaces=NS)})
    if kind=='Main':
        assert payload(a.xpath('//w:body/w:p',namespaces=NS)[0])==payload(b.xpath('//w:body/w:p',namespaces=NS)[0]),'Original title markup changed'
        assert paragraphs(c)==json.loads((D/'audit/main_expected_text.json').read_text())
    with ZipFile(original) as oz,ZipFile(tracked) as tz:
        for n in oz.namelist():
            if n.endswith('.xml') and any(v in n for v in ('comments','footnotes','endnotes','header','footer')):assert oz.read(n)==tz.read(n),(kind,n)
    changed=[]
    if kind in ['Main','Response']:
        before=paragraphs(a);after=paragraphs(c);assert len(before)==len(after)
        for i,(x,y) in enumerate(zip(before,after)):
            if x==y:continue
            assert (kind,i) in scope,('Unrequested edit',kind,i)
            changed.append(i)
            basis='; '.join(dict.fromkeys(r['basis'] for r in ledger if r['document']==kind and r['paragraph']==i))
            changes.append([kind,i,basis,x,y])
    if kind in ('Main','Supplement'):
        nt=2 if kind=='Main' else 1
        at=a.xpath('//w:body/w:tbl',namespaces=NS);ct=c.xpath('//w:body/w:tbl',namespaces=NS)
        for x,y in zip(at[:nt],ct[:nt]):assert [text(p) for p in x.xpath('.//w:p',namespaces=NS)]==[text(p) for p in y.xpath('.//w:p',namespaces=NS)]
        def pictures(path):
            with ZipFile(path) as z:
                rels={r.get('Id'):r.get('Target') for r in E.fromstring(z.read('word/_rels/document.xml.rels'))};r=E.fromstring(z.read('word/document.xml'))
                return [hashlib.sha256(z.read(posixpath.normpath(posixpath.join('word',rels[i])))).hexdigest() for i in r.xpath('//*[local-name()="blip"]/@*[local-name()="embed"]')]
        n=6 if kind=='Main' else 1
        assert pictures(original)[:n]==pictures(clean)[:n]
    report['documents'].append({'document':kind,'original_sha256':digest(original),'original_revisions_preserved':sum(sum(c.values()) for c in records(original).values()),'revision_authors':dict(authors),'accept_reject_text_verified':True,'changed_paragraphs':changed})
for p in (P/'documents').glob('*.docx'):
    with ZipFile(p) as z:
        for n in z.namelist():
            if n.endswith(('.xml','.rels')):E.fromstring(z.read(n))
frozen=json.loads((D/'audit/frozen_review_assets.json').read_text())
for p in (P/'tables').iterdir():assert digest(p)==frozen['tables/'+p.name],('Changed result table',p.name)
for p in (P/'tables').glob('*.tsv'):
    analytical_source=Path('revision_2026-11-18/outputs')/p.name
    if analytical_source.exists():assert digest(p)==digest(analytical_source),('Packet differs from current analysis output',p.name)
for p in (P/'figures').glob('*.pdf'):
    if p.name!='Figure_6.pdf':assert digest(p)==frozen['figures/'+p.name],('Unexpected figure change',p.name)
assert len(list((P/'figures').glob('*.pdf')))==16
S={'s':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
index=list(csv.DictReader((P/'review_notes/workbook_sheet_index.tsv').open(),delimiter='\t'))
with ZipFile(P/'tables/Submission_tables.xlsx') as z:
    for i,entry in enumerate(index,1):
        r=E.fromstring(z.read(f'xl/worksheets/sheet{i}.xml'))
        actual=[[(''.join(c.xpath('.//s:t/text()',namespaces=S)) if c.get('t')=='inlineStr' else c.findtext('s:v',namespaces=S) or '') for c in row] for row in r.xpath('//s:sheetData/s:row',namespaces=S)]
        expected=list(csv.reader((P/'tables'/entry['source_tsv']).open(),delimiter='\t'));assert actual==expected,entry['sheet']
def table(n):return list(csv.DictReader((P/'tables'/n).open(),delimiter='\t'))
env=table('Table_S6_environmental_associations.tsv');asv=table('Table_S3_incubation_ASV.tsv');models=table('Table_S7_adjustment_model_summary.tsv')
assert len(env)==888 and len(asv)==150 and len(table('Table_S4_incubation_family.tsv'))==42 and len(table('Table_S5_matched_samples_with_ancillary.tsv'))==62
assert {r['ASV'] for r in env if float(r['rho_unadjusted'])>0 and float(r['BH_unadjusted'])<.05}=={'sq3','sq13','sq38','sq61'}
assert all(int(r['positive_adjusted_BH'])==0 for r in models)
assert sum(float(r['block_CI_low'])>0 for r in env)==23
assert Counter(r['Class'] for r in asv)=={'Sustained':41,'Bloom':27,'None':82}
for g,n in [('Tide_Flow',2),('Site',3),('Season',4)]:
    rows=list(csv.DictReader((D/'audit'/f'ellipse_{g}.tsv').open(),delimiter='\t'));assert len({r['group'] for r in rows})==n
report['checks']={'all_original_revision_payloads_preserved':True,'only_Ryan_new_author':True,'main_title_markup_unchanged':True,'unrelated_chemistry_text_tables_and_figures_preserved':True,'all_frozen_submission_tables_unchanged':True,'workbook_sheets_match_tsv':len(index),'figure_pdfs':16,'only_MDS_figure_changed_from_previous_packet':True,'key_analysis_results_verified':True,'MDS_ellipse_group_counts_verified':True}
with (P/'review_notes/REQUEST_SCOPE_AUDIT.tsv').open('w',newline='') as f:
    w=csv.writer(f,delimiter='\t');w.writerow(['document','OG_paragraph_zero_based','request_basis','original_current_text','final_current_text']);w.writerows(changes)
for out in [D/'audit',P/'review_notes']:(out/'targeted_review_validation.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
