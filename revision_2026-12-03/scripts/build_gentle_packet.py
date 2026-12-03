"""Apply only the authorized rate-field and WT clarifications; never run models."""
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED
from lxml import etree as E
from collections import Counter
from datetime import datetime, timezone
import copy, hashlib, json, shutil
from preserve_inline_tracking import tracked_paragraph

BASE=Path('revision_2026-12-02/submission_packet')
D=Path('revision_2026-12-03'); P=D/'submission_packet'
W='http://schemas.openxmlformats.org/wordprocessingml/2006/main'
NS={'w':W}; tag=lambda n:'{'+W+'}'+n
STAMP=datetime.now(timezone.utc).isoformat(timespec='seconds').replace('+00:00','Z')
def xml(x): return E.tostring(x,xml_declaration=True,encoding='UTF-8',standalone=True)
def read(p):
    with ZipFile(p) as z:return {n:z.read(n) for n in z.namelist()}
def write(p,files):
    with ZipFile(p,'w',ZIP_DEFLATED) as z:
        for n,b in files.items():z.writestr(n,b)
def text(p):return ''.join(p.xpath('.//w:t[not(ancestor::w:del) and not(ancestor::w:moveFrom)]/text()',namespaces=NS))
def payload(e):return (e.tag,tuple(sorted(e.attrib.items())),e.text,tuple(payload(c) for c in e))
def revisions(r):return Counter(payload(x) for x in r.xpath('.//*[@w:author]',namespaces=NS))
def accept(p):
    p=copy.deepcopy(p)
    def walk(e):
        for c in list(e):
            n=E.QName(c).localname
            if E.QName(c).namespace==W and (n in ['del','moveFrom'] or n.endswith('PrChange')):e.remove(c);continue
            walk(c)
            if c.tag in [tag('ins'),tag('moveTo')]:
                i=e.index(c)
                for x in list(c):e.insert(i,x);i+=1
                e.remove(c)
    walk(p);return p
def plain(p,s):
    p=copy.deepcopy(p)
    for c in list(p):
        if c.tag!=tag('pPr'):p.remove(c)
    r=E.SubElement(p,tag('r'));t=E.SubElement(r,tag('t'));t.text=s
    return p

# Paragraph indices refer to direct body paragraphs of the unchanged 2 December files.
edits={
 'Main':{
  46:[('across four time points following acetaldehyde addition','from baseline through three time points following acetaldehyde addition'),
      ('Samples were removed from the incubation on days 0 (WT), 1 (T1), 2 (T2), and 5 (T3).',
       'WT was the raw, unamended source sample collected before incubation and acetaldehyde addition; incubation samples were collected on days 1 (T1), 2 (T2), and 5 (T3).'),
      (' The exact baseline sampling order relative to the first acetaldehyde addition is not documented.','')],
  48:[('',' ASV–uptake analyses used the measurements recorded as Acet_Deg in the sample-level rate table (Table S5).')],
  110:[('Each bar represents one observation from the single bottle.','Each bar represents WT or one observation from the single bottle.')],
  121:[('Each trajectory comprises four observations from one bottle,','Each trajectory comprises the WT baseline and three observations from one bottle,')],
 },
 'Supplement':{
  64:[('',' Here, uptake matching and all ASV association models use the Acet_Deg field; the four excluded community samples have no value in that field.')],
  65:[('One bottle was sampled at 0, 1, 2 and 5 days, dosed twice daily at 30–40 nmol L−1.',
       'One bottle was sampled at 1, 2 and 5 days, dosed twice daily at 30–40 nmol L−1.'),
      ('elapsed timestamps, first-addition order, or technical replicate design','elapsed timestamps or technical replicate design'),
      ('WT is a baseline reference.','WT is the raw, unamended source sample collected before incubation and acetaldehyde addition and serves as the baseline reference.')],
  75:[('Each point is a single-bottle observation;','WT is the pre-incubation source sample; subsequent points are single-bottle observations;')],
 },
 'Response':{
  26:[('',' WT denotes the raw, unamended source sample collected before incubation and acetaldehyde addition; it is a baseline reference, not an unamended time-matched control.')],
  58:[('',' The unadjusted and covariate-adjusted ASV associations use the same Acet_Deg measurements, with the additional salinity exclusion specified above.')],
 }
}

assert not P.exists(),'Refuse to overwrite an existing packet'
shutil.copytree(BASE,P)
# Keep prior audit records explicitly historical; replace current review guidance.
prior=P/'review_notes'; prior.rename(P/'review_notes_2026-12-02_archive')
prior.mkdir()
for f in (P/'documents').glob('*.pdf'):f.unlink() # regenerate previews from the new DOCX files
reports=[];ledger=[]
for kind,changes in edits.items():
    tf=f'{kind}_FINAL_TRACKED.docx';cf=f'{kind}_FINAL_CLEAN.docx'
    files=read(BASE/'documents'/tf);clean=read(BASE/'documents'/cf)
    original=E.fromstring(files['word/document.xml']);root=copy.deepcopy(original)
    cr=E.fromstring(clean['word/document.xml']);before_clean=copy.deepcopy(cr)
    ids=[int(x) for x in root.xpath('//@w:id',namespaces=NS) if x.lstrip('-').isdigit()]
    nextid=max([1000000]+ids)
    newids=[]
    def revision(n):
        global nextid
        nextid+=1;newids.append(str(nextid))
        return E.Element(tag(n),{tag('id'):str(nextid),tag('author'):'Ryan',tag('date'):STAMP})
    ps=root.xpath('//w:body/w:p',namespaces=NS)
    for idx,replacements in changes.items():
        raw=ps[idx];old=text(raw);new=old
        for a,b in replacements:
            if a:
                assert new.count(a)==1,(kind,idx,a)
                new=new.replace(a,b,1)
            else:new+=b
        patched=tracked_paragraph(raw,plain(raw,new),revision,W,NS)
        # Inherit visible body typography for added text, without unrelated font edits.
        candidates=raw.xpath('.//w:r[w:rPr][not(ancestor::w:del)]',namespaces=NS)
        if candidates:
            rp=max(candidates,key=lambda r:len(text(r))).find('w:rPr',NS)
            for ins in patched.xpath('.//w:ins',namespaces=NS):
                if ins.get(tag('id')) not in newids:continue
                for run in ins.findall('w:r',NS):
                    if run.find('w:rPr',NS) is None:run.insert(0,copy.deepcopy(rp))
        assert text(patched)==new
        assert not (revisions(raw)-revisions(patched)),(kind,idx,'Lost existing revision',list((revisions(raw)-revisions(patched)).keys())[:1])
        raw.getparent().replace(raw,patched)
        cp=[p for p in cr.xpath('//w:body/w:p',namespaces=NS) if text(p)==old]
        assert len(cp)==1,(kind,idx,'Clean paragraph match',len(cp))
        cp[0].getparent().replace(cp[0],accept(patched))
        ledger.append({'document':kind,'paragraph_index':idx,'before':old,'after':new,'sentence_edits':replacements})
    # Every untouched paragraph/table (including all chemistry and title content) is exact.
    oldbody=list(original.find('w:body',NS));newbody=list(root.find('w:body',NS))
    changed={i for i,(a,b) in enumerate(zip(oldbody,newbody)) if payload(a)!=payload(b)}
    expected={oldbody.index(original.xpath('//w:body/w:p',namespaces=NS)[i]) for i in changes}
    assert len(oldbody)==len(newbody) and changed==expected
    existing=revisions(original);assert not (existing-revisions(root))
    # Reject only this pass's revisions to recover the prior document XML tree exactly.
    rejected=copy.deepcopy(root)
    for e in list(rejected.xpath('//w:ins|//w:del',namespaces=NS)):
        if e.get(tag('id')) not in newids:continue
        parent=e.getparent();i=parent.index(e)
        if e.tag==tag('del'):
            for c in list(e):
                for t in c.iter(tag('delText')):
                    if not any(a.get(tag('id')) not in newids for a in t.xpath('ancestor::*[@w:author]',namespaces=NS)):t.tag=tag('t')
                parent.insert(i,c);i+=1
        parent.remove(e)
    # Run splitting can alter run boundaries, so compare text, old revision payloads and tables.
    assert [text(p) for p in rejected.xpath('//w:p',namespaces=NS)]==[text(p) for p in original.xpath('//w:p',namespaces=NS)]
    assert revisions(rejected)==existing
    files['word/document.xml']=xml(root);clean['word/document.xml']=xml(cr)
    for package in [files,clean]:
        core=E.fromstring(package['docProps/core.xml'])
        lm=core.find('{http://schemas.openxmlformats.org/package/2006/metadata/core-properties}lastModifiedBy')
        if lm is not None:lm.text='Ryan'
        package['docProps/core.xml']=xml(core)
    for n in files:
        if n not in ['word/document.xml','docProps/core.xml']:assert files[n]==read(BASE/'documents'/tf)[n]
    write(P/'documents'/tf,files);write(P/'documents'/cf,clean)
    (prior/f'{kind}_final_text.txt').write_text('\n'.join(text(p) for p in cr.xpath('//w:body//w:p',namespaces=NS)))
    reports.append({'document':kind,'changed_paragraphs':len(changes),'existing_revision_records_preserved':sum(existing.values()),'new_revision_elements':len(newids),'new_author':'Ryan','reject_this_pass_restores_prior_text_and_revisions':True,'all_other_body_blocks_exact':True,'all_media_tables_styles_relationships_unchanged':True})
for folder in ['figures','tables','reproducibility']:
    for f in (BASE/folder).rglob('*'):
        if f.is_file():assert f.read_bytes()==(P/f.relative_to(BASE)).read_bytes()
(prior/'gentle_edit_ledger.json').write_text(json.dumps(ledger,indent=2,ensure_ascii=False))
(prior/'gentle_edit_validation.json').write_text(json.dumps(reports,indent=2))
(prior/'CHANGES_THIS_PASS.txt').write_text('3 December 2026 — sentence-level clarifications only\n\nMain: identify Acet_Deg for ASV associations; clarify WT and two incubation captions.\nSupplement: clarify rate-field eligibility, WT sampling and the family-trajectory caption.\nResponse: add one sentence each on WT and consistent response usage.\n\nChemistry paragraphs and tables, numerical results, figures, analysis inputs and model outputs are unchanged. All prior tracked revision payloads are preserved; new revisions are Ryan. Rejected new revisions restore the prior text and revision records.\n\nThe JSON ledger gives exact before/after paragraphs. Earlier audits are explicitly archived in review_notes_2026-12-02_archive/.\n')
(prior/'REMAINING_WORK.txt').write_text('3 December 2026\n\nReview the three TRACKED DOCX documents, especially the nine paragraphs listed in gentle_edit_ledger.json. New edits are Ryan; prior collaborator changes remain.\n\nRyan will discuss the chemistry measurement/summary discrepancy with collaborators. Chemistry content is untouched. No response-column change or statistical rerun is proposed in this packet. Any later correction of underlying ASV-linked measurements would require reassessment of their dependent models.\n\nWT is confirmed as the pre-incubation, unamended source sample. The RJM sequence-processing pipeline is authoritative by Ryan’s instruction; these are not open experimental/provenance questions for this pass. No sequence-processing changes were made.\n\nExisting coauthor submission tasks (missing chemistry SI material, references/placeholders, figure-source quality and final journal formatting) remain listed in review_notes_2026-12-02_archive/REMAINING_WORK.txt. Those historical notes do not override the clarifications above. Finalize line/page references after copy-editing. No journal submission has been made.\n')
start='REVIEW PACKET — 3 DECEMBER 2026\n\nCopy-edit documents/Main_FINAL_TRACKED.docx, Response_FINAL_TRACKED.docx and Supplement_FINAL_TRACKED.docx. These retain the cumulative collaborator markup from the OG sources and add only the sentence-level clarifications described in review_notes/CHANGES_THIS_PASS.txt. New edits are attributed to Ryan.\n\nCLEAN DOCX files and PDF previews are reading copies; use TRACKED DOCX files to retain revision history. Word may paginate differently from LibreOffice previews.\n\nfigures/: unchanged Figures 1–10 and S1–S6 PDFs, including the MDS ellipses.\ntables/: unchanged Submission_tables.xlsx and supporting TSVs.\nreproducibility/: unchanged analysis records.\nreview_notes/: current edit ledger, checks, and remaining work.\nreview_notes_2026-12-02_archive/: prior evidence, explicitly historical.\n\nChemistry text/tables and numerical analysis results remain untouched. No models were rerun. Review and outstanding coauthor work remain before journal submission.\n'
(P/'START_HERE.txt').write_text(start)
(D/'START_HERE.txt').write_text('Open submission_packet/START_HERE.txt. This new packet supersedes the 2 December packet for copy-editing. Original packets are unchanged. Scripts here perform document edits only.\n')
print(json.dumps(reports,indent=2))
