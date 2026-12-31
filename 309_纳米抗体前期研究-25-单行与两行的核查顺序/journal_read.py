"""Read published flow-cytometry titration only, taking exact OOXML decimal values."""
from pathlib import Path
from zipfile import ZipFile
from xml.etree import ElementTree as E
from fractions import Fraction as F
from hashlib import sha256
import json, posixpath
BASE = Path(__file__).resolve().parent
SRC = BASE/'source'
P = SRC/'41467_2026_68339_MOESM4_ESM.xlsx'
DIGEST = 'b56cdce3ebd7b92898faaea42c5e682799a1dd167606645751101098880a9f6e'
def require(ok, what):
    if not ok:
        raise ValueError(what)
def workbook(p):
    require(sha256(p.read_bytes()).hexdigest()==DIGEST, 'wrong workbook')
    with ZipFile(p) as z:
        wb=E.fromstring(z.read('xl/workbook.xml'))
        sheet,=[s for s in wb.findall('.//{*}sheet') if s.get('name')=='figure 1']
        rid,=[v for k,v in sheet.attrib.items() if k.endswith('}id')]
        rels=E.fromstring(z.read('xl/_rels/workbook.xml.rels'))
        fn,=[l.get('Target') for l in rels if l.get('Id')==rid]
        q=E.fromstring(z.read(posixpath.normpath(posixpath.join('xl',fn)).lstrip('/')))
        ss=E.fromstring(z.read('xl/sharedStrings.xml'))
        v={}
        for cell in q.findall('.//{*}sheetData/{*}row/{*}c'):
            addr=cell.get('r')
            if int(addr[1:])>17:
                continue
            require(cell.find('{*}f') is None and addr not in v, addr)
            r=cell.findtext('{*}v')
            if r is None:
                continue
            if cell.get('t')=='s':
                r=''.join(t.text or '' for t in ss[int(r)].iterfind('.//{*}t'))
            else:
                require(cell.get('t','n')=='n','non-numeric '+addr)
            v[addr]=' '.join(r.split())
        require('H9:J9' in [t.get('ref')for t in q.findall('.//{*}mergeCell')],'unknown grouping')
        for addr,t in dict(B9='E',C9='flow cytometry binding',E9='RAW',G9='log Nb20b20',
                           H9='mGlyR',K9='CTRL',O9='Normalized',Q9='log Nb20b20',R9='mGlyR',U9='CTRL').items():
            require(v[addr]==t,'unexpected header '+addr)
        return v
def extract(v):
    raw={};norm={}
    for key,rc,nc in [('J_mGlyR','HIJ','RST'),('J_CTRL','KLM','UVW')]:
        raw[key]=[];norm[key]=[]
        for row in range(16,9,-1):
            log=F(v['G'+str(row)])
            require(log==F(v['Q'+str(row+1)])==4-row,'log axis discrepancy')
            # In Fig. 1e the plotted abscissa is log10(M), converted to nM.
            x=str(F(10)**(int(log)+9))
            raw[key].append([x,row,[str(F(v[c+str(row)]))for c in rc]])
            norm[key].append([x,row+1,[str(F(v[c+str(row+1)]))for c in nc]])
    return raw,norm
def main():
    raw,norm=extract(workbook(P))
    for k in raw:
        x=[F(t)for r in raw[k]for t in r[2]]
        y=[F(t)for r in norm[k]for t in r[2]]
        i=x.index(min(x));j=x.index(max(x))
        a=(y[j]-y[i])/(x[j]-x[i]);b=y[i]-a*x[i]
        loss=max(abs(a*t+b-r)for t,r in zip(x,y))
        require(a>0 and loss<F(1,10**10),'raw and normalized not affine')
        print(k, 'axis 0.001 to 1000 nM, 21 responses; scale, offset, maximum residual',
              float(a),float(b),float(loss))
    for name,data in [('journal',raw),('journal_normalized',norm)]:
        data=(json.dumps(data,indent=1)+'\n').encode()
        (SRC/(name+'.json')).write_bytes(data)
        print(name,sha256(data).hexdigest())
if __name__=='__main__':
    main()
