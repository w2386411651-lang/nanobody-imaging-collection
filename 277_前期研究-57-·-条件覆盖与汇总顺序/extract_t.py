from zipfile import ZipFile
import xml.etree.ElementTree as ET
from pathlib import Path
from hashlib import sha256
import sys
f=Path(sys.argv[1] if len(sys.argv)>1 else 'tmp/tag.xlsx')
assert sha256(f.read_bytes()).hexdigest()=='132f30dcb6fdabbc36c4805bfb4f83a9783e2b402e1fe5bc17798151f247f775'
def plain(n):return ''.join(n.itertext()).strip()
z=ZipFile(f)
def read(path):return ET.fromstring(z.read('xl/'+path+'.xml'))
sheets=[d.get('name') for d in read('workbook').findall('.//{*}sheet')]
strings=[plain(d) for d in read('sharedStrings')]
def cells(i):
 return {d.get('r'):(strings[int(v.text)] if d.get('t')=='s'else v.text,d.get('s'),d.findtext('{*}f')) for d in read('worksheets/sheet'+str(i)).findall('.//{*}c') if(v:=d.find('{*}v'))is not None and v.text}

from base import put,F,norm,assertclose
import re
assert sheets[2]=='Supplementary Figure 6'
d=cells(3);form={};shared={}
for cell in read('worksheets/sheet3').findall('.//{*}c'):
    f0=cell.find('{*}f');a=cell.get('r')
    if f0 is None:continue
    if f0.get('t')!='shared':form[a]=f0.text;continue
    si=f0.get('si')
    if f0.text:shared[si]=(a,f0.text)
    key,orig=shared[si]
    def sub(m):return chr(ord(m[1])+ord(a[0])-ord(key[0]))+str(int(m[2])+int(a[1:])-int(key[1:]))
    form[a]=re.sub(r'([A-Z])(\d+)',sub,orig)
out=[];stats=[];prefix=[]
for b,start,rr in [('A',3,[5,9,13,19]),('B',25,[26,30,34]),('C',28,[40,44,48])]:
    for r,j in enumerate(rr,start):
        prefix.append(d['B'+str(j)][0].split(' - ')[0])
        for c,k in zip('DEF','JKL'):
            assert form[k+str(r)]==c+str(j) and d[k+str(r)][0]==d[c+str(j)][0]
        x,y,v=[d[c+str(j)][0]for c in 'DEF']
        check=d['M'+str(r)][0]
        assert form['M'+str(r)]==f'K{r}/J{r}'
        assertclose(F(y)/F(x),check)
        out.append([b,j,1 if b=='A'and r<6 else 2 if b=='A' else 3,x,y,v,check])
assert [prefix.index(k)for k in prefix]==[0,0,0,3,4,4,4,4,4,4]
for b,r,end,stop,m in [('A',3,6,8,4),('BC',25,30,30,3)]:
    for c in 'JKLM':
        if b=='A':assert c+'7' not in d
        j=end+2
        for k,expr in enumerate([f'AVERAGE({c}{r}:{c}{end})',f'_xlfn.STDEV.P({c}{r}:{c}{stop})',f'{c}{j+1}/SQRT({m})']):
            a=c+str(j+k)
            assert form[a]==expr,(a,form[a],expr)
            stats.append([b,a,d[a][0],expr])
put('source/tag','panel row layer X Y Z check',out)
put('source/tag_stats','panel address cache resolved_formula',stats)
print('Goetzke: verified 30 references, 10 quotients and 24 formulas')
