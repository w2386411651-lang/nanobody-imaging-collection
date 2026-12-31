"""Exact coupled-order solver. All multiplicative comparisons use rational arithmetic."""
from sharp import *
from functools import lru_cache
from itertools import product
from collections import defaultdict
V=['1B','2B','3B','1C','2C','3C']
CTRL=[a+':'+b for s in ('B','C')for a,b in combinations([i+s for i in '123'],2)]
BASE=[j+'B:'+j+'C'for j in '123']
TARGET=dict(zip(K,map(F,[1,1,1,3000,450,7])))
SET=[(F(2,5),F(17,100)),(F(1,2),F(21,100))]
@lru_cache(None)
def bounds(k,d):
 return {s:nodes(k,s,d,True)for s in V}
@lru_cache(None)
def grids(k):
 return {s:[x for x,l,u,i in t]for s,t in bounds(k,Z).items()}
@lru_cache(None)
def rr(k):
 if TARGET[k]==1:return [O]
 f=grids(k);top=min(f[c][-1]/(2*f[b][1])for b,c in (tag.split(':')for tag in BASE))
 pts=sorted({x/y for s in V[:3]for x in f[s][1:]for y in f[s][1:]if 1<=x/y<=top}|{O,top})
 # Only open cells. At a ratio tie there are more inequalities than beside it.
 out=[(a+b)/2 for a,b in zip(pts,pts[1:])]
 return out
def index(tag):return [V.index(k)for k in tag.split(':')]
def graph(k,r,edges):
 f=grids(k);ids=[(s,j)for s in V for j in range(len(f[s]))];idx={t:i for i,t in enumerate(ids)}
 pred=[1<<i for i in range(len(ids))]
 for s,j in ids:
  if j:pred[idx[s,j]]|=1<<idx[s,j-1]
 for tag in edges:
  a,b=tag.split(':');q=r if tag in BASE else O
  for s,t,factor in ((a,b,q),(b,a,1/q)):
   i=-1
   for j,y in enumerate(f[t]):
    while i+1<len(f[s])and f[s][i+1]*factor<=y:i+=1
    if i>=0:pred[idx[t,j]]|=1<<idx[s,i]
 for j,mask in enumerate(pred):
  for i,u in enumerate(pred):
   if u&(1<<j):pred[i]=u|mask
 return ids,pred
def s_solve(k,d,h,r,edges,details=False):
 rows=bounds(k,d)
 ids,pred=graph(k,r,edges)
 m=len(V)
 labels=[V.index(s)for s,j in ids]
 A=[max(Z,rows[s][j][1])for s,j in ids];B=[rows[s][j][2]for s,j in ids]
 # Each curve is ordered. Retain the strongest implied ratio per pair of curves.
 mat=[[Z]*m for _ in V]
 why={}
 for tag in edges:
  i,j=index(tag)
  mat[i][j]=mat[j][i]=h
 for i,u in enumerate(pred):
  z=labels[i]
  if B[i]<0:return None
  while u:
   b=u.bit_length()-1;u^=1<<b
   if A[b]<=0:continue
   if B[i]==0:return None
   y=labels[b]
   if A[b]>B[i]*mat[y][z]:
    mat[y][z]=A[b]/B[i]
    if details:why[y,z]=(b,i)
 S=[O]*m
 for count in range(m):
  T=[max([S[j]]+[S[i]*mat[i][j]for i in range(m)if mat[i][j]])for j in range(m)]
  if T==S:break
  S=T
 else:return None
 if not details:return S
 vals={s:[]for s in V}
 for i,(s,j)in enumerate(ids):
  val=max(A[b]*S[labels[b]]for b in range(len(ids))if pred[i]&(1<<b))/S[labels[i]]
  assert A[i]<=val<=B[i]
  vals[s].append(str(val))
 return dict(scales={s:str(v)for s,v in zip(V,S)},ys=vals)
def quick():
 for h,d in SET:
  for k in K:
   ctrl=[tag for tag in CTRL if pinned(k,tag,O,d,h)]
   edges=BASE+ctrl
   p=s_solve(k,d,h,TARGET[k],edges,True)
   print(h,d,k,len(ctrl),ctrl,bool(p),flush=True)
   if not p:
    ok=[]
    for r in rr(k):
     if s_solve(k,d,h,r,edges):ok.append(r);break
    print('any',list(map(float,ok)),flush=True)
if __name__=='__main__':quick()
