from zipfile import ZipFile
import xml.etree.ElementTree as ET
from pathlib import Path
from hashlib import sha256
import sys
f=Path(sys.argv[1] if len(sys.argv)>1 else '../nanobody_deletion_20261230/tmp/mmc2.xlsx')
assert sha256(f.read_bytes()).hexdigest()=='550c6fa045e697b155e0521ccaf53349188d96e8f461d8106a61dddf0262c743'
def plain(n):return ''.join(n.itertext()).strip()
z=ZipFile(f)
def read(path):return ET.fromstring(z.read('xl/'+path+'.xml'))
sheets=[d.get('name') for d in read('workbook').findall('.//{*}sheet')]
strings=[plain(d) for d in read('sharedStrings')]
def cells(i):
 return {d.get('r'):(strings[int(v.text)] if d.get('t')=='s'else v.text,d.get('s'),d.findtext('{*}f')) for d in read('worksheets/sheet'+str(i)).findall('.//{*}c') if(v:=d.find('{*}v'))is not None and v.text}
from base import put,F
assert sheets[7].startswith('Fig 4E')and sheets[9].startswith('Fig 4H')
styles=read('styles').find('{*}cellXfs')
out=[]
for i,cols,key,rr in [(8,'STR','P',range(3,9)),(10,'YZX','V',range(12,17))]:
    data=cells(i);p='E'if i==8 else 'H';levels={}
    assert [data[c+str(rr.start-1)][0]for c in cols]==['ka (1/Ms)','kdis (1/s)','KD (M)']
    for r in rr:
        group=data[key+str(r)][0]
        assert data[key+str(rr.start-1)][0]=='Conc. (nM)'
        assert F(group)==([5,5,10,10,15,15]if i==8 else[10,10,5,5,5])[r-rr.start]
        values=[data[c+str(r)] for c in cols]
        assert all(v[2]is None and styles[int(v[1])].get('numFmtId')=='11' and F(v[0])>0 for v in values)
        out.append([p,r,levels.setdefault(group,len(levels)+1),*[v[0]for v in values]])
assert len(out)==11
put('source/visible','panel sheet_row stratum X Y Z',out)
print('Verified input, numeric measurements only')
