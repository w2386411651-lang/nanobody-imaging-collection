"""Additional flow-cytometry panels of a paper with shared authors. No model-dependent filtering."""
from pathlib import Path
from fractions import Fraction as F
from hashlib import sha256
from zipfile import ZipFile
from xml.etree import ElementTree as E
import json,posixpath
BASE=Path(__file__).resolve().parent
SRC=BASE/'source'
P=SRC/'41467_2026_70640_MOESM4_ESM.xlsx'
def verify(test,msg):
    if not test:
        raise ValueError(msg)
def cells(book,panel):
    wb=E.fromstring(book.read('xl/workbook.xml'))
    sheet,=[s for s in wb.findall('.//{*}sheet')if s.get('name')=='Extend data Fig. '+panel]
    rid,=[v for k,v in sheet.attrib.items() if k.endswith('}id')]
    rel=E.fromstring(book.read('xl/_rels/workbook.xml.rels'))
    target,=[t.get('Target')for t in rel if t.get('Id')==rid]
    q=E.fromstring(book.read(posixpath.normpath(posixpath.join('xl',target)).lstrip('/')))
    ss=E.fromstring(book.read('xl/sharedStrings.xml'))
    val={}
    for cell in q.findall('.//{*}sheetData/{*}row/{*}c'):
        address=cell.get('r')
        v=cell.findtext('{*}v')
        if not v:
            continue
        verify(cell.find('{*}f')is None and address not in val,address)
        if cell.get('t')=='s':
            v=''.join(t.text or '' for t in ss[int(v)].iterfind('.//{*}t'))
        else:
            verify(cell.get('t','n')=='n',address)
        val[address]=' '.join(v.split())
    return val
def export(p=P):
    verify(sha256(p.read_bytes()).hexdigest()=='26a80c0b7103f4697b120ea08ff7a70fc32e7e1af09d2805c8c4a3c5dbce9ef1','workbook has changed')
    out={}
    with ZipFile(p)as z:
        f,h,c=[cells(z,s)for s in ('1f','1h','1c')]
        for col in ('B','Q'):
            verify(c[col+'7']=='nb(nM)'and len({F(c[col+str(i)])for i in range(8,13)})==5,'1c')
        for d,tag,col,ys,beg,end in [(f,'4C10rFc','B','CDE',6,12),(f,'4C10mFc','B','FGH',6,12),
                                     (f,'5E9mFc','K','LMN',6,12),(h,'4C10 Bi','B','CDE',7,14)]:
            verify(d[ys[0]+str(beg-2)]==tag,tag)
            verify(d[col+str(beg-1)]=='nb(nM)'and d[chr(ord(col)-1)+str(beg-1)]=='Positive events(% total)',tag)
            verify([d[t+str(beg-1)]for t in ys]==['N = 1','N = 2','N = 3'],tag)
            data=[[str(F(d[col+str(i)])),i,[str(F(d[t+str(i)]))for t in ys]] for i in range(end,beg-1,-1)]
            axis=[F(row[0])for row in data]
            verify(axis==sorted(set(axis)) and min(axis)>=0 and (min(axis)==0)==(d is f),tag)
            out['S_'+tag.replace(' ','')]=data
    return out
if __name__=='__main__':
    series=export()
    b=(json.dumps(series,indent=1)+'\n').encode()
    (SRC/'shen.json').write_bytes(b)
    print(len(series),sum(len(a)for a in series.values()),sha256(b).hexdigest())
