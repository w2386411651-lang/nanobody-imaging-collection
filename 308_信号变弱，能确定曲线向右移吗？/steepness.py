"""Certified inner/outer projections on log2(r), with a symmetric Lipschitz cap.
Each block is split into two branches that normalize by the smaller vertical span.
"""
from shift import *
from decimal import Decimal,localcontext
from functools import lru_cache
@lru_cache(None)
def logbounds(q):
 if q<1:
  l,u=logbounds(1/q);return -u,-l
 if q.denominator==1 and q.numerator.bit_count()==1:
  v=F(q.numerator.bit_length()-1);return v,v
 with localcontext()as ctx:
  ctx.prec=76
  # Correctly rounded Decimal.ln with an extra decimal unit on each side.
  def ln(n):
   v=Decimal(n).ln();e=F(1,10**(75-v.adjusted()))
   return F(v)-e,F(v)+e
  a,b=ln(q.numerator);c,d=ln(q.denominator);e,f=ln(2)
  assert a>d and e>0
  S=10**23
  return F(((a-d)*S)//f,S),-F((-(b-c)*S)//e,S)

def simplify(vs):
 return [(c,m)for c,m,*_ in hull([(a,b,())for a,b in vs])]
def project(lo,hi,L,H,left,right):
 # alpha >= a*w+b*t+c and alpha <= p*w+q*t+u, w>=1.
 lower=[(L,Z)];negative=[(-H,Z)]
 for (a,b),c in lo.items():
  for (p,q),u in hi.items():
   k=a-p;m=b-q;v=u-c
   if k<0:lower.append((v/k,-m/k))
   elif k>0:negative.append((-v/k,m/k))
   elif m<0:left=max(left,v/m)
   elif m>0:right=min(right,v/m)
   elif v<0:return
   if right<left:return
 lower=simplify(lower);negative=simplify(negative)
 for a,m in lower:
  for b,n in negative:
   k=m+n;v=-a-b
   if k<0:left=max(left,v/k)
   elif k>0:right=min(right,v/k)
   elif v<0:return
   if right<left:return
 return left,right
INF=float('inf')
def union(segs):
 out=[]
 for l,u in sorted(segs):
  if not out or out[-1][1]<l:out.append((l,u))
  else:out[-1]=(out[-1][0],max(out[-1][1],u))
 return out
def intersect(a,b):
 return union([(max(l,v),min(u,w))for l,u in a for v,w in b if max(l,v)<=min(u,w)])
def cap(c,K,outer,d):
 if d<c.floor:return Z
 return min(K*logbounds(x/y)[outer]/((c.low[i]-c.high[j])/c.span-2*d)
  for i,x in enumerate(c.x)for j,y in enumerate(c.x)if x>y>0 and c.low[i]-c.high[j]>2*d*c.span)
def block(a,b,K,outer,bounded,d):
 ca=cap(a,K,outer,d);cb=cap(b,K,outer,d)
 if min(ca,cb)<1:return []
 segs=[]
 for grow in ('B','C'):
  L=O;H=ca if grow=='B'else cb
  if bounded:
   z=a.span/b.span if grow=='B'else b.span/a.span
   L=max(L,z/2);H=min(H,2*z)
  if H<L:continue
  terms=[];qs=set()
  for i,x in enumerate(a.x):
   for j,y in enumerate(b.x):
    for low in (True,False):
     if not (x and y)and ((low and x)or (not low and y)):continue
     A=a.low[i]/a.span-d if low else a.high[i]/a.span+d
     B=-b.high[j]/b.span-d if low else -b.low[j]/b.span+d
     m,c=(A,B)if grow=='B'else (B,A)
     q=None
     if x and y:
      q=logbounds(y/x)[outer ^ low]
      qs.add(q)
     terms.append((low,m,c,q))
  breaks=[-INF]+sorted(qs)+[INF]
  for l,u in zip(breaks,breaks[1:]):
   lo={};hi={}
   for low,m,c,q in terms:
    if q is not None and (l>=q if low else u<=q):
     t=-K;c+=K*q
    else:t=Z
    g,op=(lo,max)if low else (hi,min)
    g[m,t]=op(g.get((m,t),c),c)
   piece=project(lo,hi,L,H,l,u)
   if piece:segs.append(piece)
 return union(segs)
def one(p,K,outer,bounded):
 full=[(-INF,INF)]
 for a,b in p:
  part=block(a,b,K,outer,bounded,F(1,20))
  full=intersect(full,part)
 return full
def pretty(s):
 return [(round(2**float(l),7),round(2**float(u),7)) for l,u in s]
def main():
 assert __debug__
 p=blocks(load()[0],'A_G3a');out=[]
 for K in map(F,['1/2','1','2','4']):
  for bounded in (True,False):
   inner,outer=[one(p,K,b,bounded)for b in (False,True)]
   assert intersect(inner,outer)==inner
   def fmt(s):return [[str(l),str(u)]for l,u in s]
   out.append(dict(K=str(K),bounded=bounded,inner=fmt(inner),outer=fmt(outer)))
   print(K,bounded,pretty(inner),pretty(outer),flush=True)
 dump('steepness.json',out)
if __name__=='__main__':main()
