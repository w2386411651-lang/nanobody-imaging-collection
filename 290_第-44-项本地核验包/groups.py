from pathlib import Path
from collections import Counter,defaultdict
from itertools import combinations,product
import csv,sys,io
if not __debug__:raise RuntimeError("Assertions required")
def read(name):
 with open(name+'.csv',encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def save(name,h,rows):
 f=io.StringIO();w=csv.writer(f,lineterminator='\n');w.writerow(h.split());w.writerows(rows)
 p=Path(name+'.csv');b=f.getvalue().encode('utf-8-sig')
 if '--generate'in sys.argv:p.write_bytes(b)
 else:assert p.read_bytes()==b,name
U=range(1,641);T=range(3);H=range(38)
rec={int(v['row']):v for v in read('source/records')}
S=read('source/strata');G={int(r['row']):int(r['stratum'])for r in S}
F={int(r['row']):[int(r[k])for k in 'abc']for r in S}
Q=Counter((G[i],F[i][0]) for i in U)
assert all(Counter((G[i],F[i][z]) for i in U)==Q for z in T)
archive=defaultdict(set)
for r in read('source/catalog'):archive[int(r['row'])].add(r['doi'])
R='10.1080/19420862.2024.2442750'
K='10.1038/s41598-018-26338-z'
P='10.1038/s41467-023-37668-6'
O='Ortega-unpublished'
A='stAbPred_GenScript';B='stAbPred_patrick';C='stAbPred';D='aubincollab';E='pietro'
source={A:R,C:R,B:K,D:O,E:P}
def label(i):return rec[i]['label']
def orig(i):return label(i)=='NbThermo'
def roots(mode,i):
 if orig(i):return archive[i]
 if mode=='base':return set()
 if mode=='labels':return {label(i)}
 if mode=='doi' and label(i)==D:return set()
 x={source[label(i)]}
 if mode in ('history','both'):x.update(archive[i])
 if mode in ('common','both') and label(i)in {A,B,C}:x.add('common193')
 return x
def bins(mode):
 b=defaultdict(set)
 for i in U:
  for k in roots(mode,i):b[k].add(i)
 return b
def components(mode):
 parent={i:i for i in U}
 def root(i):
  while parent[i]!=i:i=parent[i]
  return i
 for v in bins(mode).values():
  for i in sorted(v):
   a,b=sorted((root(i),root(min(v))));parent[b]=a
 z=defaultdict(list)
 for i in U:z[root(i)].append(i)
 return dict(sorted(z.items(),key=lambda v:(-len(v[1]),v[0])))
modes=['labels','study','history','common','both']
def cap(mode):
 a=max(214,max(map(len,components(mode).values())))
 return (a,(641-a)//2,(640-a)//2)
