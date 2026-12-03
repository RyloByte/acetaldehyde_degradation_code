"""Word-level changes around intact collaborator revision elements.

Existing revision elements are indivisible. If an edit crosses one, preserve its
complete payload inside a Ryan deletion and insert the replacement next to it.
Unchanged collaborator edits remain in their original inline positions.
"""
from lxml import etree as E
from difflib import SequenceMatcher
import copy,re

def tracked_paragraph(raw, final, revision, W, NS):
    tag=lambda n:'{'+W+'}'+n
    def visible(x):return ''.join(x.xpath('.//w:t[not(ancestor::w:del) and not(ancestor::w:moveFrom)]/text()',namespaces=NS))
    old=visible(raw);new=visible(final)
    aa=re.findall(r'\s+|\w+|[^\w\s]',old);bb=re.findall(r'\s+|\w+|[^\w\s]',new)
    ao=[0];bo=[0]
    for t in aa:ao.append(ao[-1]+len(t))
    for t in bb:bo.append(bo[-1]+len(t))
    ops=[(op,ao[i],ao[j],bo[k],bo[l]) for op,i,j,k,l in SequenceMatcher(None,aa,bb,autojunk=False).get_opcodes()]
    units=[];pos=0
    for child in raw:
        if child.tag==tag('pPr'):continue
        s=visible(child);n=len(s)
        # Only plain text runs may be split. All authored/complex elements stay intact.
        atomic=child.tag!=tag('r') or bool(child.xpath('.//*[@w:author]|self::*[@w:author]',namespaces=NS)) or any(c.tag not in [tag('rPr'),tag('t')] for c in child)
        units.append((pos,pos+n,child,s,atomic));pos+=n
    assert pos==len(old)
    edits=[[a,b,c,d] for op,a,b,c,d in ops if op!='equal']
    def mapped(pos,right):
        matches=[]
        for op,a,b,c,d in ops:
            if a<=pos<=b:
                matches.append(c+(pos-a) if op=='equal' else (d if right else c))
        return (max if right else min)(matches)
    # Expand changed ranges only where needed to keep an original revision whole.
    for edit in edits:
        for a,b,child,s,atomic in units:
            if not atomic or a==b:continue
            u,v,x,y=edit
            if (u<b and v>a) or (u==v and a<u<b):
                if a<u:edit[0]=a;edit[2]=min(x,mapped(a,False))
                if b>v:edit[1]=b;edit[3]=max(y,mapped(b,True))
    merged=[]
    for edit in edits:
        if merged and edit[0]<=merged[-1][1]:
            z=merged[-1];z[1]=max(z[1],edit[1]);z[2]=min(z[2],edit[2]);z[3]=max(z[3],edit[3])
        else:merged.append(edit[:])
    p=copy.deepcopy(raw)
    for c in list(p):
        if c.tag!=tag('pPr'):p.remove(c)
    emitted_zero=set()
    def original_span(start,end,deleted=False,include_final=False):
        for j,(a,b,child,s,atomic) in enumerate(units):
            if a==b:
                if j in emitted_zero or not (start<=a<end or include_final and a==end):continue
                emitted_zero.add(j);c=copy.deepcopy(child)
            else:
                lo=max(a,start);hi=min(b,end)
                if lo>=hi:continue
                if lo==a and hi==b:c=copy.deepcopy(child)
                else:
                    assert not atomic,('Split original revision',a,b,lo,hi)
                    c=copy.deepcopy(child)
                    for t in list(c):
                        if t.tag!=tag('rPr'):c.remove(t)
                    t=E.SubElement(c,tag('t'));t.set('{http://www.w3.org/XML/1998/namespace}space','preserve');t.text=s[lo-a:hi-a]
            if deleted:
                for t in c.iter(tag('t')):
                    if not t.xpath('ancestor::*[@w:author]',namespaces=NS):t.tag=tag('delText')
                wrap=revision('del');wrap.append(c);p.append(wrap)
            else:p.append(c)
    rp=final.find('.//w:r/w:rPr',NS)
    def insert(s):
        if not s:return
        wrap=revision('ins');r=E.SubElement(wrap,tag('r'))
        if rp is not None:r.append(copy.deepcopy(rp))
        t=E.SubElement(r,tag('t'));t.set('{http://www.w3.org/XML/1998/namespace}space','preserve');t.text=s;p.append(wrap)
    pos=0
    for a,b,c,d in merged:
        original_span(pos,a);original_span(a,b,True);insert(new[c:d]);pos=b
    original_span(pos,len(old),include_final=True)
    assert len(emitted_zero)==sum(a==b for a,b,*_ in units)
    return p
