"""Certified h continuum for T27 at the second setting. No floating-point operations in the proof."""
from math import isqrt
from itertools import combinations
from functools import lru_cache
from fractions import Fraction as F
from cohort import get,dump
import triples
T=('T271B','T272B','T273B')
N=10**35
key1=('T272B@37','T271B@34')
key2=('T273B@33','T273B@40')
def ends(x):return ((x*N).__floor__(),(x*N).__ceil__())
def mid(b,c):
 a=isqrt(b[0]*c[0]);v=b[1]*c[1];z=isqrt(v)
 return a,z+int(z*z<v)
def split(P,Q):return {k:mid(P[k],Q[k])for k in P}
def rates(P,Q):
 return {i:(min(P[i][0],Q[i][0]),max(P[i][1],Q[i][1]))for i in P}
def interval(W,terms,skip=False):
 lo,hi=F(0),None
 for i,j,a,b in terms:
  if skip and(i,j)in (key1,key2):continue
  s=a*W[i][1]-b*W[j][0];v=(b-a)*N
  if s>0:hi=min(hi,v/s)if hi is not None else v/s
  if s<0:lo=max(lo,v/s)
  if (s==0 and v<0)or(hi is not None and (hi<lo or hi<=0)):return None
 return lo,hi
def active(W):
 a,b=edges[key1];c,d=edges[key2]
 i,j=key1;m,n=key2
 blo=b*W[j][0]-a*W[i][1];bhi=b*W[j][1]-a*W[i][0]
 clo=c*W[m][0]-d*W[n][1];chi=c*W[m][1]-d*W[n][0]
 assert blo>0 and clo>0
 return (a-b)*N/bhi,(a-b)*N/blo,(d-c)*N/chi,(d-c)*N/clo
def visit(p,q,P,Q,terms,depth=0):
 assert depth<54
 W=rates(P,Q)
 v=interval(W,terms)
 if v:return [(str(p),str(q),'yes',str(v[0]),str(v[1]))]
 if len(terms)==len(full):
  if p>=F(3,2):
   l,u,L,U=active(W)
   if l>U:return [(str(p),str(q),'no')]
   if depth>=40:
    t=interval(W,terms,skip=True)
    assert t and t[0]<min(l,L) and max(u,U)<t[1]
    return [(str(p),str(q),'active')]
 m=(p+q)/2;M=split(P,Q)
 return visit(p,m,P,M,terms,depth+1)+visit(m,q,M,Q,terms,depth+1)
def main():
 global full,edges
 triples.src=get('cohort')['series']
 rows={i:triples.points(i,F('.21'),1)for i in T}
 assert 2*max(t[0][0]for t in rows.values())<=min(t[-1][0]for t in rows.values())
 base={n:1/(x*10**9)for t in rows.values()for x,l,u,n in t}
 P={i:ends(x)for i,x in base.items()};Q={i:ends(x*x)for i,x in base.items()}
 def terms(keys):
  return [(m,n,l,u*(1 if i==j else 2))for i in keys for j in keys for x,l,_,m in rows[i]for y,_,u,n in rows[j]if l>0]
 full=terms(T);edges={(i,j):(a,b)for i,j,a,b in full}
 a,b=edges[key1];c,d=edges[key2]
 i,j=key1;m,n=key2
 # d/dh (b*p_j^h - a*p_i^h) < 0 and d/dh(c*p_m^h - d*p_n^h)>0, h>=1.
 assert a>b>0 and d>c>0 and base[m]>1>base[n]>0
 assert F(1,90)<base[i]<base[j]<F(1,3)and b*base[j]>5*a*base[i]
 # For all h>=1 the first denominator stays positive, second too.
 assert c*base[m]>d*base[n]
 assert active(P)[1]<active(P)[2] and active(Q)[0]>active(Q)[3]
 output={}
 for t in [*combinations(T,2),T]:
  blocks=visit(F(1),F(2),P,Q,terms(t))
  assert all(v[1]==w[0]for v,w in zip(blocks,blocks[1:]))
  if t!=T:assert set(v[2]for v in blocks)=={'yes'}
  output['/'.join(t)]=blocks
  print(t,len(blocks))
 states=[v[2]for v in blocks]
 k=states.index('active');w=len(states)-states[::-1].index('active')
 assert set(states[:k])=={'yes'}and set(states[w:])=={'no'}and set(states[k:w])=={'active'}
 left,right=blocks[k][0],blocks[w-1][1]
 assert F(right)-F(left)<F(1,10**10)
 print(left,right,float(F(left)),float(F(right)))
 dump('exponent.json',dict(H=2,d=.21,threshold=[left,right],parts=output))
if __name__=='__main__':main()
