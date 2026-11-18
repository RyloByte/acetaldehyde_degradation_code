"""Verify document packages and original preservation; export a readable edit ledger."""
from pathlib import Path
from zipfile import ZipFile
from lxml import etree as E
import csv, hashlib, json
D=Path('revision_2026-11-16'); ns={'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
checks=[]
for p in (D/'documents').glob('*.docx'):
    with ZipFile(p) as z:
        assert z.testzip() is None
        root=E.fromstring(z.read('word/document.xml'))
    text='\n'.join(root.xpath('//w:t[not(ancestor::w:del)]/text()',namespaces=ns))
    assert 'Top of Form' not in text and 'Bottom of Form' not in text
    checks.append(f'{p.name}: valid DOCX; no visible form artifacts; {len(text)} current-text characters')
(D/'audit/document_checks.txt').write_text('\n'.join(checks)+'\n')
ledger=json.loads((D/'audit/edit_ledger.json').read_text());out=[]
for i,x in enumerate(ledger,1):
    out.extend([f'EDIT {i}: {x["document"]}',f'Location: {x.get("paragraph_index",x.get("image_relationship",x.get("table","appended")))}'])
    if 'before_current_text' in x:out.extend(['BEFORE (current text, excluding tracked deletions):',x['before_current_text']])
    out.extend(['AFTER / CHANGE:',x.get('after',x.get('replacement',x.get('change',''))),''])
(D/'audit/edit_ledger.txt').write_text('\n'.join(out))
with (D/'audit/source_checksums.tsv').open() as f: rows=list(csv.DictReader(f,delimiter='\t'))
errors=[]
for r in rows:
    p=Path(r['path'])
    if not p.exists() or hashlib.sha256(p.read_bytes()).hexdigest()!=r['sha256']:errors.append(str(p))
assert not errors,errors
checks.append(f'{len(rows)} original inputs match pre-revision SHA-256 checksums.')
(D/'audit/source_preservation_check.txt').write_text(checks[-1]+'\n')
print('\n'.join(checks))
