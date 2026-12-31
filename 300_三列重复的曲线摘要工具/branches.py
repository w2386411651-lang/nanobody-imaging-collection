"""Univariate spectral factors for the prior h=1 statistic. Verified disjoint root balls."""
from globalfit import *
from restore import modulus,supplement,count
from flint import acb_poly
from itertools import product,combinations
from seeds import prepare,seed
import numpy as np
def branches(R):
 rec=supplement(R);z,P,T=modulus(rec['summary']);n=len(z)
 assert count(rec)[1]==2**(n-2)
 old=ctx.prec;ctx.prec=250
 try:
  scale=F(10000)
  B=acb_poly([f(v*scale**j)for j,v in enumerate(T)])
  roots=B.roots(1e-37,512)
  assert len(roots)==2*n-2
  assert not any(a.overlaps(b)for a,b in combinations(roots,2))
  upper=sorted([a for a in roots if a.imag>0],key=lambda a:float(a.real.mid()))
  assert len(upper)==n-1 and all(any(a.conjugate().overlaps(b)for b in roots)for a in upper)
  Z={};G=samplegram(R);matches=[]
  for s in product([0,1],repeat=n-2):
   bits=(0,*s);key=''.join(map(str,bits))
   q=acb_poly.from_roots([z.conjugate()if i else z for i,z in zip(bits,upper)])*f(T[-1]*scale**(2*n-2)).sqrt()
   V=[q(-f(v/scale))/f(evaluate(P[i],-v))for i,v in enumerate(z)]
   assert all((w*w.conjugate()).real.overlaps(f(G[i][i]))for i,w in enumerate(V))
   if all((a*b.conjugate()).real.overlaps(f(G[i][j]))for i,a in enumerate(V)for j,b in enumerate(V)):matches.append(key)
   Z[key]=V
  assert len(matches)==1
  gap=min(abs((a[0]*a[1].conjugate()-b[0]*b[1].conjugate()).real).lower()for a,b in combinations(Z.values(),2))
  assert gap>0
  return Z,matches[0],float(gap)
 finally:ctx.prec=old
def run():
 R=data()['X8'];Z,match,gap=branches(R);x,mu,_=prepare(R)
 print('matched',match,'pair gap',gap)
 res={}
 for key,V in Z.items():
  G=np.array([[float((a*b.conjugate()).real.mid())for b in V]for a in V])
  val=seed(x,mu,G)
  res[key]=dict(seed=val,first_inner=G[0,1])
  print(key,val)
 dump('branch_seeds',dict(match=match,min_spacing=gap,items=res))
if __name__=='__main__':run()
