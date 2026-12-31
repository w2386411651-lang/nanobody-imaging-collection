"""Offline check, reading published identifiers, reference metadata and printed scores only."""
import sys
from pathlib import Path
import re,csv,json,hashlib,math,itertools
from decimal import Decimal as D
from collections import Counter,defaultdict
from statistics import mean,median
import openpyxl
base=Path(sys.argv[1])if len(sys.argv)>1 else Path('tmp')
data=base if (base/'acs_61202867.xlsx').exists() else Path('../nanobody_evidence_20261212/inputs')
def tab(f,skip=0):
 with f.open(encoding="utf-8-sig",newline="")as q:return list(csv.reader(q))[skip:]
def read(f):
 with f.open(encoding="utf-8-sig",newline="")as q:return list(csv.DictReader(q))
def logs(name):
 a=json.loads((data/name).read_bytes())
 p=re.compile(r"^>> (.*)_([.0-9]+) - Pred ([.0-9]+) \(error: ([.0-9]+)\) <<")
 for c in a['cells']:
  for o in c.get("outputs",[]):
   for line in o.get("text",[]):
    m=p.match(line)
    if m:
     k,y,x,ae=m.groups()
     assert abs(D(y)-D(x))==D(ae)
     yield k,D(y),D(x)
f=data/'acs_61202867.xlsx'
w=openpyxl.load_workbook(f,data_only=True,read_only=True)
def table(n,c,d,h):
 return list(w['Table S'+str(n)].iter_rows(min_row=3,max_row=h+2,min_col=c,max_col=d,values_only=True))
s=table(12,2,5,83);m=table(12,8,11,118);u=table(11,2,5,6)
e=tab(base/'six.csv',1)
b=tab(base/'feb83.csv',1) if (base/'feb83.csv').exists()else tab(Path('../nanobody_missing_20261229/tmp/feb83.csv'),1)
j=list(logs('ext_202501.ipynb'));z=list(logs('ext_test_set_study.ipynb'))
nm=tab(data/'NanoMelt_83_external_dataset.csv',4);

def clean(t):
 return re.sub(r'^https?://(dx\.)?doi\.org/','',t.strip(),flags=re.I).casefold()
tags={'stabpred paper':'U1','in the lab':'U2','internal thesis':'U3'}
assert all(hashlib.sha256((data/n).read_bytes()).hexdigest()==k for n,k in (
 ('acs_61202867.xlsx','c81cf4a2f564607b1ee8da243c4dc7a7df5149b27582a5097bf75c3a0eb2864e'),
 ('NanoMelt_83_external_dataset.csv','d6e74f91dab98beacfe87413c4a194995adda322473b8b67aa137f22e3f9e52f'),
 ('ext_202501.ipynb','170a4fb517e079ea88987c3d092d59d3ca431cbbaac2c9ee2ea23ecea4dc8abb'),
 ('ext_test_set_study.ipynb','819da771fea56426f394fe93bcfe4881f0b4308dd7fa086c29a2dd9c4f8cd377')))
assert len(s)==len(j)==len(z)==len(nm)==len(b)==len(set(q[0]for q in s))==83
assert all(q[0]==r[0]==v[0]==t[0]==h[0]and D(str(q[1]))==D(t[2])==v[1]==r[1]==D(h[1])and D(h[2])==D(str(q[3])) for q,r,v,t,h in zip(s,j,z,nm,b))
assert Counter(p[2]for p in j)==Counter(D(str(q[3]))for q in s)
assert sum(p[2]!=D(str(q[3]))for p,q in zip(j,s))==63
assert [i+1 for i,(a,c)in enumerate(zip(j,z))if a[2]!=c[2]]==[3,4,5]
assert len(e)==len(u)==len(set(x[0]for x in e))==6
assert all(a[0]==c[0]and D(a[2])==D(str(c[1]))and D(a[4])==D(str(c[3]))for a,c in zip(e,u))
assert not {clean(a[0])for a in u}&{clean(c[0])for c in s+m}
def out(f,h,rows):
 with Path('source/'+f+'.csv').open('w',encoding='utf-8',newline='')as q:
  W=csv.writer(q,lineterminator='\n');W.writerow(h.split());W.writerows(rows)
names=[clean(t[9])for t in nm]
dois=list(dict.fromkeys(a for a in names if a.startswith('10.')))
assert len(dois)==14 and sum(a in dois for a in names)==70
g={a:'D%02d'%(i+1) for i,a in enumerate(dois)};g.update(tags)
assert set(names)==set(g)
out('sources','group reference',[(k,n)for n,k in g.items()])
out('scores83','row group method actual first final printed jan july',[(i+1,g[names[i]],nm[i][3],j[i][1],b[i][3],s[i][2],s[i][3],j[i][2],z[i][2])for i in range(83)])

print('Verified 83, 6 and 118 roster checks; 2 named logs; 14 DOI groups.')

from xml.etree import ElementTree as et
file=base/'tempro.xml'
if not file.is_file():file=Path('../nanobody_source_20261229/tmp/tempro.xml')
assert hashlib.sha256(file.read_bytes()).hexdigest()=='e49e8a2474a3866495ae7163bcc4677e412feb03e9357f7ef06c3c0aa2d62505'
def txt(t):return ' '.join(''.join(t.itertext()).split())
xml=et.parse(file)
art=xml.find('.//table-wrap[@id="Tab4"]')
head=[txt(t) for t in art.iter('th')][2:6]
assert head==['Actual Tm','ESM_650M','ESM_3B','ESM_15B']
published=[[txt(p)for p in t.findall('td')[2:6]]for t in art.iter('tr') if len(t.findall('td'))>=6]
assert len(published)==6
assert all(D(row[0].split('±')[0].strip())==D(x[2])for row,x in zip(published,e))
out('scores6','row actual first final TEMPRO TEMPRO_original ESM_650M ESM_3B ESM_15B',[(i+1,a[2],a[3],c[2],a[1],a[4],*r[1:])for i,(a,c,r)in enumerate(zip(e,u,published))])
hfile=base/'feb19.csv'
if not hfile.is_file():hfile=Path('../nanobody_missing_20261229/tmp/feb19.csv')
h=tab(hfile,1)
assert len(h)==131
assert not {clean(a[0])for a in u}&{clean(t[0])for t in h}
n=sum(D(t[1])==D(six[2])and abs(D(t[2])-D(str(obs[2])))<=D('.005')and abs(D(t[4])-D(six[1]))<=D('.005')for six,obs in zip(e,u)for t in h)
assert n==1
print('6 centers match the earlier table. Only 1 numerical triplet coincides, without a shared name.')
