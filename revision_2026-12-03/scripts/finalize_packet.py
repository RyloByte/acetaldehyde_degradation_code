"""Verify PDF previews and archive the document-only packet."""
from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
import hashlib,json,re,subprocess

D=Path('revision_2026-12-03');P=D/'submission_packet'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def norm(t):return ' '.join(re.sub(r'(?m)^\s*\d+\s*$','',t).split())
reports=[]
for p in sorted((P/'documents').glob('*.pdf')):
    t=subprocess.check_output(['pdftotext',str(p),'-'],text=True)
    assert 'Acet_Deg' in norm(t) and 'raw, unamended' in norm(t)
    if 'CLEAN' in p.name:
        assert 'The exact baseline sampling order' not in norm(t)
        assert 'first-addition order' not in norm(t)
    info=subprocess.check_output(['pdfinfo',str(p)],text=True)
    pages=int(re.search(r'Pages:\s+(\d+)',info).group(1))
    reports.append({'file':p.name,'pages':pages,'text_characters':len(t),'sha256':sha(p)})
assert len(reports)==6
(P/'review_notes/render_validation.json').write_text(json.dumps(reports,indent=2))
(P/'review_notes/VISUAL_REVIEW.txt').write_text('PDF previews rendered with LibreOffice. Reviewed pages containing the rate-field and WT clarifications in clean and tracked copies. Body text remains legible and within page bounds. Cumulative markup includes earlier deletions; the clean copies show accepted text. Word may paginate differently.\n')
for folder in ['figures','tables','reproducibility']:
    for f in (P/folder).rglob('*'):
        if f.is_file():assert sha(f)==sha(Path('revision_2026-12-02/submission_packet')/f.relative_to(P))
manifest=P/'review_notes/PACKET_MANIFEST.tsv'
manifest.write_text('path\tbytes\tsha256\n'+''.join(f'{f.relative_to(P)}\t{f.stat().st_size}\t{sha(f)}\n' for f in sorted(P.rglob('*')) if f.is_file() and f!=manifest))
archive=D/'Acetaldehyde_review_packet_2026-12-03.zip'
with ZipFile(archive,'w',ZIP_DEFLATED) as z:
    for f in sorted(P.rglob('*')):
        if f.is_file():z.write(f,f.relative_to(D))
with ZipFile(archive) as z:assert z.testzip() is None
print(json.dumps({'archive':str(archive),'bytes':archive.stat().st_size,'packet_files':sum(f.is_file() for f in P.rglob('*')),'pdfs':reports},indent=2))
