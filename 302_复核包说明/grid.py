"""Pointwise plot ranges. Bracket K edges with verified inequalities."""
from cert import *
from focus import dy
def sample(model,h):
 a=model.box(h,h);b=model.box(h,h,True)
 if a is None:return None
 assert b is not None and a[0]>0 and a[1] and not any(b[2:])
 edges=[]
 for j in (1,0):
  # The float only proposes bounds; exact comparisons must pass afterwards.
  v=float(a[j])**(-1/float(h));i=round(v*100000)
  lo,hi=F(i-1,100000),F(i+1,100000)
  assert power(1/lo,h)[0]>a[j]and power(1/hi,h)[1]<b[j] if j==1 else power(1/lo,h)[0]>b[j]and power(1/hi,h)[1]<a[j]
  edges.append(i)
 return edges
def grid(P):
 out={}
 for k,st,den,modes in [('P3_9','free',64,['file','all']),('T32','main',8192,['rank'])]:
  out[k]={'den':den}
  for md in modes:
   m=Model(P[k],st,md)
   out[k][md]=[sample(m,1+F(i,den))for i in range(65)]
   print(k,md,sum(bool(v)for v in out[k][md]),flush=True)
 dump('grid',out)
if __name__=='__main__':grid(get('panels'))
