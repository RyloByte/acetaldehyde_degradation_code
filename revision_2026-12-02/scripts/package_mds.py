from pathlib import Path
from lxml import etree as E
import subprocess,re
D=Path('revision_2026-12-02');F=D/'submission_packet/figures';tmp=Path('/tmp/clark_final_ellipses');tmp.mkdir(exist_ok=True)
def record(*args):pass
SVG='http://www.w3.org/2000/svg'
def compose(names,cols,rows,out,width,height):
 root=E.Element('{'+SVG+'}svg',nsmap={None:SVG});root.set('width',str(width)+'pt');root.set('height',str(height)+'pt');root.set('viewBox',f'0 0 {width} {height}')
 for i,name in enumerate(names):
  path=tmp/(out+str(i)+'.svg');subprocess.run(['pdftocairo','-svg',str(D/'figures'/name),str(path)],check=True)
  txt=path.read_text();ids=re.findall(r'\bid="([^"]+)"',txt)
  for old in sorted(ids,key=len,reverse=True):
   new=f'p{i}_{old}';txt=txt.replace('id="'+old+'"','id="'+new+'"').replace('#'+old+'"','#'+new+'"').replace('#'+old+')','#'+new+')')
  el=E.fromstring(txt.encode());el.set('x',str((i%cols)*width/cols));el.set('y',str((i//cols)*height/rows));el.set('width',str(width/cols));el.set('height',str(height/rows));root.append(el)
  label=E.SubElement(root,'{'+SVG+'}text',x=str((i%cols)*width/cols+8),y=str((i//cols)*height/rows+18),style='font-family:Times New Roman;font-size:16px;font-weight:bold');label.text='ABC'[i]
 path=tmp/(out+'.svg');path.write_bytes(E.tostring(root));subprocess.run(['inkscape',str(path),'--export-type=pdf','--export-filename='+str(F/(out+'.pdf'))],check=True,stdout=subprocess.DEVNULL)
 record(out+'.pdf',', '.join(names),'Vector panels composed in caption order')
compose(['Figure_6_Tide_Flow.pdf','Figure_6_Site.pdf','Figure_6_Season.pdf'],1,3,'Figure_6',504,1008)
