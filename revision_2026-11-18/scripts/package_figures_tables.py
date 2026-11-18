from pathlib import Path
from zipfile import ZipFile
from lxml import etree as E
from reportlab.pdfgen import canvas
from reportlab.lib.utils import ImageReader
from PIL import Image
import shutil,subprocess,re,io,csv,json
D=Path('revision_2026-11-18');P=D/'submission_packet';F=P/'figures';T=P/'tables';tmp=Path('/tmp/clark_final_panels');tmp.mkdir(exist_ok=True)
manifest=[]
def record(name,source,note):manifest.append({'file':name,'source':source,'note':note})
# Original chemistry figures: preserve embedded source pixels, do not claim vector originals.
with ZipFile(P/'documents/Main_FINAL_CLEAN.docx') as z:
 rel={x.get('Id'):x.get('Target') for x in E.fromstring(z.read('word/_rels/document.xml.rels'))}
 for num,rids in [(1,['rId8']),(2,['rId9']),(3,['rId10']),(4,['rId11','rId12','rId13'])]:
  imgs=[z.read('word/'+rel[x]) for x in rids];w=504;gap=12;heights=[w*Image.open(io.BytesIO(x)).height/Image.open(io.BytesIO(x)).width for x in imgs];height=sum(heights)+gap*(len(imgs)-1);c=canvas.Canvas(str(F/f'Figure_{num}.pdf'),pagesize=(w,height));y=height
  for b,h in zip(imgs,heights):y-=h;c.drawImage(ImageReader(io.BytesIO(b)),0,y,width=w,height=h);y-=gap
  c.save();record(f'Figure_{num}.pdf','Embedded image(s) in original manuscript','Raster source preserved; request coauthor vector/high-resolution original if required by journal. Figure 4 panels follow source order.' if num==4 else 'Raster source preserved; request coauthor vector/high-resolution original if required by journal.')
# Standalone revised vector PDFs.
for n,src in [(5,'Figure_5_environmental_phyla.pdf'),(7,'Figure_7_incubation_phyla.pdf'),(8,'Figure_8_incubation_orders.pdf'),(9,'Figure_9_descriptive_trajectories.pdf'),(10,'Figure_10_descriptive_CLR.pdf')]:
 shutil.copy2(D/'figures'/src,F/f'Figure_{n}.pdf');record(f'Figure_{n}.pdf',src,'Original revised PDF')
for n,src in [(3,'Figure_S3_environmental_sensitivity.pdf'),(4,'Figure_S4_all_incubation.pdf'),(5,'Figure_S5_candidate_sensitivity.pdf'),(6,'Figure_S6_family_trajectories.pdf')]:
 shutil.copy2(D/'figures'/src,F/f'Figure_S{n}.pdf');record(f'Figure_S{n}.pdf',src,'Original revised PDF')
# Compose vector panel PDFs via vector SVG export, prefixing all IDs to avoid collisions.
SVG='http://www.w3.org/2000/svg'
def compose(names,cols,rows,out,width,height):
 root=E.Element('{'+SVG+'}svg',nsmap={None:SVG});root.set('width',str(width)+'pt');root.set('height',str(height)+'pt');root.set('viewBox',f'0 0 {width} {height}')
 for i,name in enumerate(names):
  path=tmp/(out+str(i)+'.svg');subprocess.run(['pdftocairo','-svg',str(D/'figures'/name),str(path)],check=True)
  txt=path.read_text();ids=re.findall(r'\bid="([^"]+)"',txt)
  for old in sorted(ids,key=len,reverse=True):
   new=f'p{i}_{old}';txt=txt.replace('id="'+old+'"','id="'+new+'"').replace('#'+old+'"','#'+new+'"').replace('#'+old+')','#'+new+')')
  el=E.fromstring(txt.encode());el.set('x',str((i%cols)*width/cols));el.set('y',str((i//cols)*height/rows));el.set('width',str(width/cols));el.set('height',str(height/rows));root.append(el)
 path=tmp/(out+'.svg');path.write_bytes(E.tostring(root));subprocess.run(['inkscape',str(path),'--export-type=pdf','--export-filename='+str(F/(out+'.pdf'))],check=True,stdout=subprocess.DEVNULL)
 record(out+'.pdf',', '.join(names),'Vector panels composed in caption order')
compose(['Figure_6_Tide_Flow.pdf','Figure_6_Site.pdf','Figure_6_Season.pdf'],1,3,'Figure_6',504,1008)
compose([f'Figure_S2_{g}_{m}.pdf' for g in ['Tide_Flow','Site','Season'] for m in ['Observed','Shannon','Faith_PD']],3,3,'Figure_S2',720,720)
# Extract original SI correlation figure for conversion.
with ZipFile(P/'documents/Supplement_FINAL_CLEAN.docx') as z:
 rel={x.get('Id'):x.get('Target') for x in E.fromstring(z.read('word/_rels/document.xml.rels'))};(tmp/'Figure_S1.wmf').write_bytes(z.read('word/'+rel['rId6']))
proc=subprocess.run(['inkscape',str(tmp/'Figure_S1.wmf'),'--export-type=pdf','--export-filename='+str(F/'Figure_S1.pdf')],capture_output=True,text=True)
if proc.returncode!=0 or not (F/'Figure_S1.pdf').exists():raise RuntimeError('S1 conversion failed: '+proc.stderr)
record('Figure_S1.pdf','Embedded WMF in original supplement','Converted from supplied WMF; verify rendering against original')
# Only active submission tables, excluding obsolete audit alternatives.
for src in ['Table_S2_predicted_EC_FINAL.tsv','Table_S3_incubation_ASV.tsv','Table_S4_incubation_family.tsv','Table_S5_matched_samples_with_ancillary.tsv','Table_S6_environmental_associations.tsv','Table_S7_adjustment_model_comparison.tsv','Table_S7_adjustment_model_summary.tsv','alpha_omnibus.tsv','alpha_pairwise_BH.tsv','pseudocount_sensitivity_main.tsv']:
 shutil.copy2(D/'outputs'/src,T/src)
# Include supplementary statistical outputs cited by figure captions and methods.
for p in (D/'outputs').glob('*'):
 if p.suffix=='.tsv' and any(x in p.name.lower() for x in ['permanova','dispersion','beta_']):shutil.copy2(p,T/p.name)
# Export the already-embedded main Tables 1–2 and supplemental Table S1 as editable TSVs.
ns={'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
for doc,targets in [('Main',[(0,'Table_1.tsv'),(1,'Table_2.tsv')]),('Supplement',[(0,'Table_S1.tsv')])]:
 with ZipFile(P/'documents'/f'{doc}_FINAL_CLEAN.docx') as z:r=E.fromstring(z.read('word/document.xml'))
 tables=r.xpath('//w:body/w:tbl',namespaces=ns)
 for index,name in targets:
  with (T/name).open('w',newline='') as f:
   w=csv.writer(f,delimiter='\t')
   for row in tables[index].findall('w:tr',ns):w.writerow([' '.join(''.join(p.xpath('.//w:t/text()',namespaces=ns)) for p in cell.findall('w:p',ns)) for cell in row.findall('w:tc',ns)])
with (P/'review_notes/figure_manifest.tsv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=['file','source','note'],delimiter='\t');w.writeheader();w.writerows(manifest)
print('Packaged',len(manifest),'figure PDFs and',len(list(T.glob('*.tsv'))),'tables.')
