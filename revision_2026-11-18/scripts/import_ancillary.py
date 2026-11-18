"""Read the supplied OOXML workbook without an optional Excel dependency; verify all keys."""
from pathlib import Path
from zipfile import ZipFile
import xml.etree.ElementTree as E
import csv,datetime,re,json,hashlib
D=Path('revision_2026-11-18');p=D/'outputs/salinity_temp_data.xlsx';ns={'s':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
with ZipFile(p) as z:
    wb=E.fromstring(z.read('xl/workbook.xml'));pr=wb.find('s:workbookPr',ns)
    assert pr is None or pr.get('date1904','0') not in ['1','true']
    strings=[''.join(x.itertext()) for x in E.fromstring(z.read('xl/sharedStrings.xml'))] if 'xl/sharedStrings.xml' in z.namelist() else []
    rows=[]
    for r in E.fromstring(z.read('xl/worksheets/sheet1.xml')).findall('.//s:sheetData/s:row',ns):
        row={}
        for c in r:
            assert c.find('s:f',ns) is None,'Unexpected formula; inspect workbook'
            v=c.find('s:v',ns);inline=c.find('s:is',ns)
            t=v.text if v is not None else ''.join(inline.itertext()) if inline is not None else ''
            row[re.sub(r'\d','',c.get('r'))]=strings[int(t)] if c.get('t')=='s' and t else t
        rows.append(row)
header=rows[0];data=[{name:r.get(col,'') for col,name in header.items()} for r in rows[1:]]
with (D/'outputs/Table_S5_matched_samples.tsv').open() as f:matched=list(csv.DictReader(f,delimiter='\t'))
expected={r['SampleID']:r for r in matched};assert len(data)==len(expected)==62
assert len({r['SampleID'] for r in data})==62
for r in data:
    r['Date']=(datetime.date(1899,12,30)+datetime.timedelta(days=int(float(r['Date'])))).isoformat()
    e=expected[r['SampleID']]
    for k in ['Sample_Num','Site','Date']:assert r[k]==e[k],(r['SampleID'],k,r[k],e[k])
    assert r['Temperature_C'] and float('-inf')<float(r['Temperature_C'])<float('inf')
    if r['Salinity']:assert float('-inf')<float(r['Salinity'])<float('inf')
    if r['Salinity']:assert r['Salinity_units'].strip().lower()=='psu'
with (D/'outputs/ancillary_verified.tsv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=header.values(),delimiter='\t');w.writeheader();w.writerows(data)
report={'source':str(p),'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'rows':len(data),'unique_samples':62,'missing_temperature':0,'missing_salinity':sum(not r['Salinity'] for r in data),'all_identifiers_dates_sites_match':True,'temperature_C_range':[min(float(r['Temperature_C']) for r in data),max(float(r['Temperature_C']) for r in data)],'salinity_psu_range':[min(float(r['Salinity']) for r in data if r['Salinity']),max(float(r['Salinity']) for r in data if r['Salinity'])],'notes':[r for r in data if r['source_or_notes']]}
(D/'audit/ancillary_import.json').write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
