"""Exact four-row continuum scan with integer weights. No parameter grid."""
from fractions import Fraction as F
from pathlib import Path
from itertools import combinations,product
from math import prod,lcm
import json
def source():
 return json.loads(Path('source/published.json').read_bytes())
def dump(f,d):Path(f).write_bytes((json.dumps(d,indent=1)+'\n').encode())
class Scan:
 def __init__(self,X):
  unit=lcm(*(v.denominator for v in X))
  x=[int(v*unit)for v in X]
  assert x==sorted(set(x))and x[0]>=0
  self.quads=[]
  for ids in combinations(range(len(x)),4):
   z=[x[i]for i in ids]
   V=[prod(t-u for u in z if t!=u)for t in z]
   base=lcm(*map(abs,V))
   a=[base//d for d in V]
   c=[g*t*t for g,t in zip(a,z)];b=[2*g*t for g,t in zip(a,z)]
   den=[3*sum(map(abs,v))for v in [a,b,c]]
   self.quads.append((ids,a,b,c,*den))
 def __call__(self,Y):
  # Y contains the three signed observation sums times 100. mean = Y/300.
  best=0;support=None
  for ids,a,b,c,da,db,dc in self.quads:
   i,j,k,h=ids
   v1=-10*Y[i];v2=-10*Y[j];v3=-10*Y[k];v4=-10*Y[h]
   A=v1*a[0]+v2*a[1]+v3*a[2]+v4*a[3]
   B=v1*b[0]+v2*b[1]+v3*b[2]+v4*b[3]
   C=v1*c[0]+v2*c[1]+v3*c[2]+v4*c[3]
   # The three coefficient ratios form an upper bound since the denominator
   # coefficients are positive. The first and last are attainable as limits.
   low=max(best,A//da,C//dc)
   hi=B//db+1
   while hi-low>1:
    q=(low+1)if hi-low>8 and low==best else (low+hi)//2
    b0=B-q*db
    if b0>0 and b0*b0>=4*(A-q*da)*(C-q*dc):
     low=q
    else:hi=q
   if low>best:best=low;support=ids
  return best,support
def run(rows):
 X=[F(x)for x,_,_ in rows]
 y=[[F(t)*100 for t in r]for x,h,r in rows]
 assert all(t.denominator==1 for a in y for t in a)and y[0]==[0,0,0]
 y=[[int(v)for v in row]for row in y]
 S=list(map(sum,y))
 T=Scan(X)
 def both(q):return [T(q)[0],T([-v for v in q])[0]]
 a,b=both(S)
 print('original',a,'reverse',b,'support',T(S)[1],flush=True)
 data=[]
 for indices in product(range(3),repeat=7):
  v=[t-2*row[j]for t,row,j in zip(S,y,(0,)+indices)]
  data.append(both(v))
 print('min/max one-flip and opposite',[(min(col),max(col))for col in zip(*data)],flush=True)
 return dict(plus=a,minus=b,one=data)
if __name__=='__main__':
 out={k:run(v)for k,v in source().items()}
 dump('score.json',out)
