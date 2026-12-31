"""Common-K audit by direct cross-curve inequalities in t, bypassing the box projection."""
from itertools import combinations
from fractions import Fraction as F
from cohort import get,dump
from functools import lru_cache
from read_cftr import load
from math import sqrt
@lru_cache(None)
def points(i,d,h):
 rows=src[i]
 y=[[F(v)for v in a]for x,j,a in rows]
 D=max(map(max,y))-min(map(min,y))
 b=sum(y[0])/len(y[0])
 return [(F(x)**h,min(a)-b-d*D,max(a)-b+d*D,i+'@'+str(j))for (x,j,_),a in zip(rows[1:],y[1:])]
@lru_cache(None)
def check(ids,H,d,h):
 curves=[points(i,d,h)for i in ids]
 if 2**h*max(c[0][0]for c in curves)>min(c[-1][0]for c in curves):return None
 l,r=F(0),None
 low=high=None
 for i,A in enumerate(curves):
  for j,B in enumerate(curves):
   f=1 if i==j else H
   for x,a,_,m in A:
    for y,_,b,n in B:
     if b<=0:return None
     if a<=0:continue
     slope=a/x-f*b/y;offset=f*b-a
     if slope==0:
      if offset<0:return None
     else:
      z=offset/slope
      if slope<0 and z>l:l=z;low=(m,n)
      if slope>0 and (r is None or z<r):r=z;high=(m,n)
     if r!=None and (r<=0 or r<l):return None
 return dict(tlo=str(l),thi=str(r),low=low,high=high)
def synthetic():
 grid=[1,10]
 bands=[[(10,50),(1,50)],[(1,F(5,4)),(1,50)],[(5,10),(1,12)]]
 cert={'01':[(61,5),(31,24)],'02':[(21,1),(11,1)],'12':[(6,4),(11,1)]}
 for k,W in cert.items():
  a,t=zip(*W)
  assert max(a)<=2*min(a)and max(t)<=5*min(t)
  for idx,(amp,w)in zip(k,W):
   for x,(l,u)in zip(grid,bands[int(idx)]):
    assert l<=F(amp*x,x+w)<=u
 from hill import Band,solve
 q=[Band([(F(x),F(l),F(u))for x,(l,u)in zip(grid,v)],1)for v in bands]
 assert all(solve(p,F(2))for p in combinations(q,2)) and not solve(q,F(2))
 return cert
def main():
 global src
 src=get('cohort')['series']
 _,m=load()
 hits={};cnt=0
 for v in get('groups').values():
  if not v['same']:continue
  ids=tuple(v['ids']);par=F(v['H']),F(v['d']),v['h']
  assert bool(check(ids,*par))==bool(v['solution']);cnt+=1
  missed=[]
  for t in combinations(ids,3):
   pairs={'/'.join(p):check(p,*par)for p in combinations(t,2)}
   if all(pairs.values())and not check(t,*par):
    missed.append(list(t))
    hits[str(par)+' '+str(t)]=pairs
  assert missed==v['three_bad']
 assert len(hits)==8 and cnt==108
 example=('T271B','T272B','T273B')
 assert check(example,F(2),F('.21'),1)
 edges={};ranges={}
 for p in [*combinations(example,2),example]:
  l,r=F(0),F(1)
  def ok(q):return check(p,F(2),q,2)
  assert not ok(l)and ok(r)
  for _ in range(45):
   mid=(l+r)/2
   if ok(mid):r=mid
   else:l=mid
  edges['/'.join(p)]=[str(l),str(r)]
  a=ok(F('.21'))
  if a:ranges['/'.join(p)]=[sqrt(float(F(a[t])))for t in ['tlo','thi']]
  print(p, float(l),float(r),a)
 maxpair=max(F(v[1])for v in list(edges.values())[:3]);triple=F(list(edges.values())[-1][0])
 assert maxpair<F('.21')<triple and len(ranges)==3
 print(ranges)
 dump('triples.json',dict(checks=cnt,distinct=hits,raw={k:m['A_T27_'+str(i)+'_B']for i,k in enumerate(example,1)},roots=edges,K=ranges,synthetic=synthetic()))
if __name__=='__main__':main()
