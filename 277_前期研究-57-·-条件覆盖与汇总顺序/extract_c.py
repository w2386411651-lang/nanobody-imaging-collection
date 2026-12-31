from zipfile import ZipFile
import xml.etree.ElementTree as ET
from pathlib import Path
from hashlib import sha256
import sys
f=Path(sys.argv[1] if len(sys.argv)>1 else 'tmp/control.xlsx')
assert sha256(f.read_bytes()).hexdigest()=='db86f488a8ba0c16fbeedabcd0bb06e4b7991eede28c763fca094feae219c4c6'
def plain(n):return ''.join(n.itertext()).strip()
z=ZipFile(f)
def read(path):return ET.fromstring(z.read('xl/'+path+'.xml'))
sheets=[d.get('name') for d in read('workbook').findall('.//{*}sheet')]
strings=[plain(d) for d in read('sharedStrings')]
def cells(i):
 return {d.get('r'):(strings[int(v.text)] if d.get('t')=='s'else v.text,d.get('s'),d.findtext('{*}f')) for d in read('worksheets/sheet'+str(i)).findall('.//{*}c') if(v:=d.find('{*}v'))is not None and v.text}

from base import put,F,norm,avg,pop,assertclose
out=[];stats=[];sig=[];labels=set()
for i,panel in [(4,'3c'),(9,'4c'),(10,'4d'),(11,'4e')]:
    assert sheets[i-1]=='Figure '+panel
    d=cells(i)
    label,c,stop,unit=('N','O',16,'nM') if i<10 else ('L','M',15,'µM')
    assert d[c+'12'][0]=='Kd ('+unit+')'
    labels.add(d[label+'12'][0]);values=[]
    for r in range(13,stop+1):
        key=d[label+str(r)][0];assert key.endswith(' µM')
        level=['0.11','0.33','1','3','9','27'].index(key.split()[0])-1
        v=d[c+str(r)][0];values.append(norm(v))
        out.append([panel,r,level,unit,v])
    for k,x,func in [(2,avg(values),'AVERAGE'),(3,pop(values),'_xlfn.STDEV.P')]:
        t=c+str(stop+k);v,_,formula=d[t]
        assert formula==f'{func}({c}13:{c}{stop})'
        assertclose(x,v);stats.append([panel,t,v,formula])
assert len(labels)==1 and sheets[12]=='Figure 4g'
d=cells(13); levels={}
for b,rr in [('U',range(6,13)),('V',range(25,31))]:
    for r in rr:
        key=norm(d['B'+str(r)][0])
        sig.append([b,r,levels.setdefault(key,len(levels)+1),*[d[c+str(r)][0]for c in 'CDE']])
    assert d['B'+str(rr.stop)][0]=='control'
assert len(levels)==7 and [v[2] for v in sig[7:]]==list(range(1,7))
put('source/cao','panel row layer unit value',out)
put('source/cao_stats','panel address cache formula',stats)
put('source/signal','panel row layer u v w',sig)
print('Cao: matched labels and verified 8 formula results')
