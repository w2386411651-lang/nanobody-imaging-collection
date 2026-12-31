"""Independent checks of exact rank witnesses; no matching, fitting or third-party libraries."""
from pathlib import Path
from decimal import Decimal as D
import json,hashlib,csv,itertools
from copy import deepcopy
def read(f):return json.loads(Path(f).read_bytes(),parse_float=D)
def mustfail(fn):
 try:fn()
 except AssertionError:return
 raise ValueError('bad witness accepted')
def check(pair,w):
 n=len(pair);c=w['chains'];o=w['order'];v=w['vals'];r=D(w['t'])/200
 assert r>=0 and len(o)==len(set(o))==len(c)and min(o)>=0 and max(o)<n
 assert sorted(j for h in c for j in h)==list(range(n))
 for h in c:
  assert h
  for i,j in itertools.combinations(h,2):
   u,t=pair[i];a,b=pair[j]
   assert (u-a)*(t-b)<0 and min(abs(u-a),abs(t-b))>2*r
 assert len(v)==2
 for k,row in enumerate(v):
  assert len(row)==len(o) and row==sorted(row)
  for j,y in zip(o,row):assert abs(pair[j][k]-D(y)/200)<=r
def main():
 if not __debug__:raise RuntimeError('Assertions required')
 p=Path('source/other.json')
 assert hashlib.sha256(p.read_bytes()).hexdigest()=='2c200cb19303651b7dda75f0632e6ffa1b4d999525f68d70dfe83679a09af948'
 pair=[(a,b)for i,j,a,b,s in read(p)if s=='ok']
 assert len(pair)==47
 inv=[];non=[]
 for i,j in itertools.combinations(range(len(pair)),2):
  a,b=pair[i];u,t=pair[j];x=a-u;y=b-t
  if x*y!=0:non.append((i,j))
  if x*y<0:inv.append(min(abs(x),abs(y)))
 proofs=read('rank_proofs.json')
 assert {D(p['t'])for p in proofs}=={0,10,20,50,100,200}|{d*100 for d in inv}
 table=list(csv.reader(open('排序界限.csv',encoding='utf-8-sig')))[1:]
 assert len(proofs)==len(table)
 prev=100
 for p,row in zip(proofs,table):
  check(pair,p)
  t=p['t'];kept=len(p['order']);drop=len(pair)-kept
  assert [D(v)for v in row]==[D(t)/200,sum(100*d>t for d in inv),drop,kept,int(drop!=prev)]
  assert drop<=prev
  prev=drop
 assert prev==0
 bad=deepcopy(proofs[0]);bad['vals'][0][0]-=1;mustfail(lambda:check(pair,bad))
 bad=deepcopy(proofs[0]);bad['chains'][0]=[];mustfail(lambda:check(pair,bad))
 bad=deepcopy(proofs[-1]);bad['t']-=1;mustfail(lambda:check(pair,bad))
 # Shortest path between two tie-broken orders gives a best worst pairwise loss.
 a=sorted(range(len(pair)),key=lambda j:pair[j])
 b=sorted(a,key=lambda j:pair[j][1])
 def dist(x,y):
  return sum((x.index(i)-x.index(j))*(y.index(i)-y.index(j))<0 for i,j in non)
 assert dist(a,b)==len(inv)==89 and len(non)==1078
 c=a.copy();steps=0;best=999
 for k,j in enumerate(b):
  l=c.index(j)
  while l>k:
   c[l],c[l-1]=c[l-1],c[l];l-=1;steps+=1
   assert dist(a,c)==steps and dist(c,b)==len(inv)-steps
   best=min(best,max(steps,len(inv)-steps))
 assert best==45 and c==b
 print('Verified',len(proofs),'rank certificates, 3 negative controls, minimax disagreements',best,'of',len(non))
if __name__=='__main__':main()
