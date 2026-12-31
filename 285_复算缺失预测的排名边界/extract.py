"""Optional archive checks. Uses only identifiers, bibliography and printed numbers.
See sources.md for the fixed versions and file names. No network calls.
"""
from pathlib import Path
from collections import Counter,defaultdict
import csv,hashlib,math,json,re
from decimal import Decimal as D
from fractions import Fraction as F
import sys
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path('tmp')
a=root if (root/'acs_61202867.xlsx').is_file()else Path('../nanobody_evidence_20261212/inputs')
b=Path('../nanobody_origin_20261229')

def records(p):
 with p.open(encoding='utf-8-sig')as q:return list(csv.DictReader(q))
def table(p):
 with p.open(encoding='utf-8-sig')as q:return list(csv.reader(q))
def out(name,h,rows):
 with Path(name+'.csv').open('w',encoding='utf-8',newline='')as f:
  wr=csv.writer(f,lineterminator='\n')
  wr.writerow(h.split());wr.writerows(rows)
ed=records(b/'source/editions.csv')if (b/'source/editions.csv').is_file()else [{k:v for k,v in t.items()if k!='NanoMelt'}for t in records(Path('source/combined.csv'))]
sc=records(b/'source/scores.csv') if (b/'source/scores.csv').is_file()else [t for t in records(Path('source/combined.csv'))if t['row118']]
S={t["row118"]:t for t in sc}
assert len(ed)==131 and len(S)==118
for t in ed:
 if t['row118']:assert all(D(S[t['row118']][k])==D(t[k])for k in ('actual','NBsTem','TEMPRO','DeepSTABp'))
 t['NanoMelt']=S[t['row118']]['NanoMelt']if t['row118']else ''

with Path('source/combined.csv').open('w',encoding='utf8',newline='')as q:
 w=csv.DictWriter(q,fieldnames=list(ed[0]),lineterminator='\n');w.writeheader();w.writerows(ed)

def local(t):return table(root/(t+'.csv'))[1:]
u=local('feb19')
if (root/'Tm_updating.csv').is_file():
 h=[[t[0],t[2],t[3]]for t in table(root/'Tm_updating.csv')[1:]]
else:h=table(b/'tmp/h0.csv')+table(b/'tmp/h1.csv')
assert len(h)==767
assert len(u)==len(ed)and all(tuple(D(t[k])for k in ['actual','NBsTem','DeepSTABp','TEMPRO'])==tuple(map(D,s[1:]))for t,s in zip(ed,u))
def canon(x):return x.casefold().strip()
def index(r,k):
 d=defaultdict(list)
 for i,v in enumerate(r,1):d[canon(v[k])].append((i,v))
 return d
def matches(r,k,y):
 d=index(r,k)
 return [[(i,int(D(v[y])==D(w[1])))for i,v in d.get(canon(w[0]),[])] for w in u]
M={v:matches(r,k,y)for v,r,k,y in [('nm1',table(a/'NanoMelt_640_nanobody_apparent_melting_temperatures.csv')[1:],1,4),('nm2',table(a/'dataset_640.csv')[1:],1,5),('n83',table(a/'NanoMelt_83_external_dataset.csv')[4:],0,2),('a83',table(a/'roster_2025.csv')[1:],0,2),('early',h,0,1)]}

M['feb83']=matches(local('feb83'),0,1)
def key(t):return [canon(x[0])for x in local(t)]

S83=local('feb83')
import openpyxl
w=openpyxl.load_workbook(a/'acs_61202867.xlsx',data_only=True,read_only=True)
s=list(w['Table S12'].iter_rows(min_row=3,max_row=85,min_col=2,max_col=5,values_only=True))

assert hashlib.sha256((a/'acs_61202867.xlsx').read_bytes()).hexdigest()=='c81cf4a2f564607b1ee8da243c4dc7a7df5149b27582a5097bf75c3a0eb2864e'
p=root/'prior.csv' if (root/'prior.csv').exists() else Path('../nanobody_trace_20261229/source/prior.csv')
assert hashlib.sha256(p.read_bytes()).hexdigest()=='3cb0861a37e15317f796aa7cf4d5b0eb32637ac75f242e32e82a2bb4afe390b5'
links={int(t['row83']):int(t['row118'])for t in records(p)}
assert len(links)==len(set(links.values()))==46
assert len(s)==len(S83)==len(set(key('feb83')))==83
assert all(o[0].strip().lower()==z[0].strip().lower() and D(o[1])==D(str(z[1])) and D(o[2])==D(str(z[3]))for o,z in zip(S83,s))
out('source/version83','row83 row118 actual NanoMelt NBsTem_Feb NBsTem_final',[(i,links.get(i,''),o[1],o[2],o[3],z[2])for i,(o,z)in enumerate(zip(S83,s),1)])
K=key('feb19')
assert len(set(K))==131
assert key('feb21')==key('mar5') and key('apr24')==key('apr24b')
assert set(key('feb21'))==set(K) and len(set(key('apr24')))==118
R=list(w['Table S12'].iter_rows(min_row=3,max_row=120,min_col=8,max_col=11,values_only=True))
assert [canon(r[0])for r in R]==key('apr24')
assert all(D(str(r[k]))==D(S[str(j)][m])for j,r in enumerate(R,1)for k,m in enumerate(('actual','NBsTem','NanoMelt'),1))
assert all(K[int(t['row131'])-1]==key('apr24')[int(t['row118'])-1]for t in ed if t['row118'])
plus={canon(q[1])for q in local('patch')if q[0]=='+'}
minus={canon(q[1])for q in local('patch')if q[0]=='-'}
assert len(plus)==16 and len(minus)==29 and plus<=minus and minus-plus==set(K)-set(key('apr24'))
archives=['dec143','dec142','feb19','feb21','mar5','apr24','apr24b']
order={n:i+1 for i,n in enumerate(K)}
for t in archives:
 for n in key(t):
  if n not in order:order[n]=len(order)+1
out('source/orders','version ordinal label_id',[(t,i,order[n])for t in archives for i,n in enumerate(key(t),1)])
out('source/patch','row131 membership',[(i+1,'both' if t in plus else 'minus' if t in minus else 'context')for i,t in enumerate(K)])
out('source/namecheck','panel row131 candidates same_number',[(k,i+1,len(z),sum(v for j,v in z))for k,m in M.items()for i,z in enumerate(m)])
print('Article S12 and 7 historical name lists checked. No new molecular matching performed.')

src=root/'catalog_panel.csv'
if not src.exists():src=Path('../nanobody_source_20261229/source/panel.csv')
panel={int(t['id']):t for t in records(src)}
other=[]
for i,(k,t) in enumerate(zip(K,ed),1):
 assert t['catalog_flag']==str(int(bool(re.fullmatch(r'sdab\d+',k))))
 if not int(t['catalog_flag']):continue
 r=panel[int(k[4:])]
 assert r['row118']==t['row118']
 other.append((i,r['actual'],int(r['core']or 0)))
assert len(other)==62 and sum(r[2]for r in other)==45
out('source/alternate','row131 archived core',other)
