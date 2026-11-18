from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
from xml.etree import ElementTree as E
import csv,re
P=Path('revision_2026-11-18/submission_packet');S='http://schemas.openxmlformats.org/spreadsheetml/2006/main';R='http://schemas.openxmlformats.org/officeDocument/2006/relationships';REL='http://schemas.openxmlformats.org/package/2006/relationships';CT='http://schemas.openxmlformats.org/package/2006/content-types'
def xml(x):return E.tostring(x,encoding='UTF-8',xml_declaration=True)
def tag(n):return '{'+S+'}'+n
def col(n):
 out=''
 while n:n,r=divmod(n-1,26);out=chr(65+r)+out
 return out
wb=E.Element(tag('workbook'));sheets=E.SubElement(wb,tag('sheets'));rels=E.Element('Relationships',xmlns=REL);ct=E.Element('Types',xmlns=CT)
E.SubElement(ct,'Default',Extension='rels',ContentType='application/vnd.openxmlformats-package.relationships+xml');E.SubElement(ct,'Default',Extension='xml',ContentType='application/xml');E.SubElement(ct,'Override',PartName='/xl/workbook.xml',ContentType='application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml')
rootrel=E.Element('Relationships',xmlns=REL);E.SubElement(rootrel,'Relationship',Id='rId1',Type=R+'/officeDocument',Target='xl/workbook.xml')
files={};names=set();manifest=[]
for i,p in enumerate(sorted((P/'tables').glob('*.tsv')),1):
 name=p.stem[:31]
 if name in names:name=name[:27]+'_'+str(i)
 names.add(name);E.SubElement(sheets,tag('sheet'),name=name,sheetId=str(i),attrib={'{'+R+'}id':'rId'+str(i)})
 E.SubElement(rels,'Relationship',Id='rId'+str(i),Type=R+'/worksheet',Target=f'worksheets/sheet{i}.xml');E.SubElement(ct,'Override',PartName=f'/xl/worksheets/sheet{i}.xml',ContentType='application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml')
 sh=E.Element(tag('worksheet'));views=E.SubElement(sh,tag('sheetViews'));view=E.SubElement(views,tag('sheetView'),workbookViewId='0');E.SubElement(view,tag('pane'),ySplit='1',topLeftCell='A2',activePane='bottomLeft',state='frozen');data=E.SubElement(sh,tag('sheetData'));rows=list(csv.reader(p.open(),delimiter='\t'));maxc=max(map(len,rows))
 for ri,row in enumerate(rows,1):
  rr=E.SubElement(data,tag('row'),r=str(ri))
  for ci,v in enumerate(row,1):
   cell=E.SubElement(rr,tag('c'),r=col(ci)+str(ri))
   if ri>1 and re.fullmatch(r'-?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?',v):E.SubElement(cell,tag('v')).text=v
   else:cell.set('t','inlineStr');tt=E.SubElement(E.SubElement(cell,tag('is')),tag('t'));tt.set('{http://www.w3.org/XML/1998/namespace}space','preserve');tt.text=v
 E.SubElement(sh,tag('autoFilter'),ref=f'A1:{col(maxc)}{len(rows)}');files[f'xl/worksheets/sheet{i}.xml']=xml(sh);manifest.append([name,p.name,len(rows)-1])
files.update({'[Content_Types].xml':xml(ct),'_rels/.rels':xml(rootrel),'xl/workbook.xml':xml(wb),'xl/_rels/workbook.xml.rels':xml(rels)})
with ZipFile(P/'tables/Submission_tables.xlsx','w',ZIP_DEFLATED) as z:
 for n,b in files.items():z.writestr(n,b)
with (P/'review_notes/workbook_sheet_index.tsv').open('w',newline='') as f:w=csv.writer(f,delimiter='\t');w.writerow(['sheet','source_tsv','data_rows']);w.writerows(manifest)
print('Wrote',len(manifest),'worksheets')
