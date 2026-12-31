"""Universal gain-limit check. h=1/H, 0 is a continuous relaxation only."""
from profile_pairs import *
from functools import lru_cache
def env(a,b,r,pin):
 lo,hi=bounds(a,b,r)
 if not pin:return hull(lines(a,b,lo,hi))
 d=max(a.floor,b.floor);arr=[(d,Z,())]
 for i,j in lo:
  if i*j:
   x=a.low[i]/a.span;y=-b.high[j]/b.span
   if max(x,y)>d:arr.append((x,y-x,()))
 for i,j in hi:
  if i*j:
   x=-a.high[i]/a.span;y=b.low[j]/b.span
   if max(x,y)>d:arr.append((x,y-x,()))
 return hull(arr)
def signature(a,b,r,pin):
 return a.span,b.span,tuple((x,y)for x,y,*_ in env(a,b,r,pin))
@lru_cache(None)
def opt(sig):
 a,b,v=sig;z=hull([(x,y,())for x,y in v])
 pts=[Z,O]+[x[3]for x in z[1:]if 0<=x[3]<=1]
 return min((val(z,t),t)for t in pts)[1]
@lru_cache(100000)
def loss(sig,h):
 a,b,v=sig
 t=min(b/(b+a*h),max(h*b/(a+h*b),opt(sig)))
 return max(x+y*t for x,y in v)
def joined(grid,positive=False):
 allq=sorted({x for p in grid for x in list(p)[::2]})
 seq=[list(p)for p in grid]
 L=max(g[0]for g in seq);R=min(g[-1]for g in seq)
 def at(g,p,r):
  i=bisect_right(g,r)-1
  if g[i]!=r and i%2==0:i+=1
  return p[g[i]]
 out={}
 for i,q in enumerate(allq):
  for r in ([q]if i==0 else [(q+allq[i-1])/2,q]):
   if L<=r<=R and (not positive or r>1):
    out.setdefault(tuple(at(g,p,r)for g,p in zip(seq,grid)),r)
 return out
def prep(k):
 t=dataset('native')[k];null=[];joint_right=[];joint_other=[];singles=[]
 for key,kind,a,b in pairs(t):
  x,y=pinned(a),pinned(b)
  if kind=='null':
   null.append((signature(x,y,O,True),key))
  if kind=='paired':
   R={r:signature(x,y,r,True)for r in events(a,b)if r>=1}
   L={r:signature(a,b,r,False)for r in events(a,b)if r<=1}
   joint_right.append(R);joint_other.append(L);singles.extend([(z,r,key)for r,z in L.items()])
 j=joined(joint_right,True)
 return null,j,joined(joint_other),singles
def build(k):
 c,rt,le,singles=prep(k)
 @lru_cache(None)
 def limits(h):
  C=max((loss(s,h),name)for s,name in c)
  P=min((max(loss(s,h)for s in ss),r)for ss,r in rt.items())
  U=min((max(loss(s,h)for s in ss),r)for ss,r in le.items())
  V=min((loss(s,h),r,name)for s,r,name in singles)
  return C,P,U,V
 return limits
def trace(k):
 q=build(k)
 for h in [F(i,10)for i in range(11)]:
  res=q(h)
  print(k,float(h),[round(float(s[0])*100,3) for s in res],res[0][1],float(res[2][1]),res[3][-1])
if __name__=='__main__':
 for k in ('A_T4','A_T8','A_G3a'):trace(k)
