"""Only archived predictions, 1-based paper rows, and historical memberships."""
from pathlib import Path
import csv,io,hashlib,json,gzip,sys
from collections import Counter,defaultdict
from decimal import Decimal
from itertools import combinations,product
from functools import lru_cache
import numpy as np
if not __debug__:raise RuntimeError('Run with assertions enabled')
def read(s):
 with open(s+'.csv',encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def out(s,h,data):
 b=io.StringIO();w=csv.writer(b,lineterminator='\n')
 w.writerow(h.split());w.writerows(data)
 p=Path(s+'.csv');v=b.getvalue().encode('utf-8-sig')
 if '--generate'in sys.argv:p.write_bytes(v)
 else:assert p.read_bytes()==v,s
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
for n,h in [('equal.csv','ea3192af4db15272e7319fdc784662e5abbf131cb75473183cd2e6832a1e3f17'),('multiple.csv','2d0977c030ce054b2b4af5a171108ab0e071ef23f2e1b4a84eb35a63b2363033'),('numbers.json.gz','e58f51bcadfa46733c1c5c7db07cfc12afc076317cd945494880bf872719ed1c'),('papers.csv','bbcf5668bda77969bdd69809998a595eb3a15c93eac5c07edfb146f10f03172b'),('strata.csv','91a487bb7085f1172e10a2332ecafee5dbf7f24bd97f3f1eaf2228499b583d3f')]:
 assert digest('source/'+n)==h
z=json.loads(gzip.decompress(Path('source/numbers.json.gz').read_bytes()),parse_float=Decimal)
R=range(3);U=range(1,641);A=range(56)
Y=[None]+z['Y']
F={int(r['row']):tuple(int(r[k])for k in 'abc')for r in read('source/strata')}
assert list(F)==list(U) and list(map(list,zip(*F.values())))==z['F']
M=z['names'][:56]
P=np.pad(np.array(z['P'][:56],dtype=float).transpose(1,2,0),((0,0),(1,0),(0,0)))
assert P.shape==(3,641,56)and np.isfinite(P).all()
# Float conversion preserves all comparisons, including ties.
for m in A:
 for t in R:
  ii=sorted(U,key=lambda i:z['P'][m][t][i-1])
  assert all((z['P'][m][t][i-1]<z['P'][m][t][j-1])==(P[t,i,m]<P[t,j,m]) for i,j in zip(ii,ii[1:]))
E=np.abs(P-np.array([0.]+list(map(float,Y[1:])))[None,:,None])
D=read('source/papers')
N={};Q={};methods={}
for r in D:
 i=int(r['row']);N.setdefault(r['doi'],len(N)+1);Q[i]=N[r['doi']];methods[i]=r['method']
paper={g:[i for i in Q if Q[i]==g]for g in N.values()}
wide={g:v[:]for g,v in paper.items()}
for r in read('source/multiple'):wide[N[r['doi']]].append(int(r['row']))
assert len(Q)==403 and len(paper)==58
doi={v:k for k,v in N.items()}
def binof(i,j):return sum(abs(Y[i]-Y[j])>=d for d in [2,5,10])
pairs=[(i,j)for v in paper.values()for i,j in combinations(v,2)if methods[i]==methods[j]and Y[i]!=Y[j]]
assert len(pairs)==2479
fits={(t,a):[i for i in Q if F[i][t]==a]for t,a in product(R,R)}
def joint(i,j):return [t for t in R if not j or F[i][t]==F[j][t]]
def training(i,t,scope=405):return sum(F[j][t]!=F[i][t]for j in (wide if scope==405 else paper)[Q[i]])
def items(kind):return pairs if kind=='pair'else [(i,0)for i in Q]
def points(kind,scope=405,drop=None,allpairs=False):
 for i,j in items(kind):
  ts=[t for t in joint(i,j)if (t,F[i][t])!=drop]
  x={t:training(i,t,scope)for t in ts}
  if len(set(x.values()))<2:continue
  l,h=min(x.values()),max(x.values())
  steps=[(a,b)for a,b in product(ts,ts)if (x[a]<x[b]if allpairs else x[a]==l and x[b]==h)]
  yield i,j,l,h,steps
if __name__=='__main__':
 print(Counter(len(joint(i,j))for i,j in pairs))
 for kind in ('pair','row'):
  x=list(points(kind))
  print(kind,len(x),len({Q[i]for i,j,l,h,s in x}),Counter((l==0,len(s))for i,j,l,h,s in x))
  print([(k,n)for k,n in Counter(Q[i]for i,j,l,h,s in x).most_common(8)])
