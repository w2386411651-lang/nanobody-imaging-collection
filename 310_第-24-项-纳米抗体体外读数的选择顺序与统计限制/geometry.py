"""Exploratory exact-gap bounds for two ways of treating missing identifiers."""
import sys,os
sys.path.insert(0,os.path.abspath('../../.research-deps'))
from scores import source,dump
from fractions import Fraction as F
import numpy as np, math, itertools
from numpy.polynomial import Polynomial as P
from scipy.optimize import linprog, minimize_scalar
from pathlib import Path
def table(key,drop=False):
 rows=source()[key][int(drop):]
 x=np.array([float(F(x))for x,_,_ in rows]);y=np.array([[float(F(q))for q in row]for _,_,row in rows])
 return x,y
def diagnostics(x,Y,mode):
 n=Y.shape[1];m=Y.mean(1);Z=np.sort(Y,axis=1)
 se=Y.std(1,ddof=1)/np.sqrt(n)
 norm=n*(n-1)
 best=-np.inf
 for ids in itertools.combinations(range(len(x)),4):
  t=x[list(ids)]
  fac=[1/math.prod(a-b for b in t if b!=a)for a in t]
  w=[P([q,1])**2*d for q,d in zip(t,fac)]
  B=-sum(f*m[i]for f,i in zip(w,ids))
  if mode=='band':
   S=sum((1 if j%2 else -1)*f*se[i]for j,(f,i)in enumerate(zip(w,ids)))
   D=S*S
  else:
   V=[sum(f*(Z[i,j if h%2 else n-1-j]-m[i])for h,(f,i)in enumerate(zip(w,ids)))for j in range(n)]
   D=sum(f*f for f in V)/norm
  d=2*B.deriv()*D-B*D.deriv()
  for k in [1.e-10,1.e12]+[t.real for t in d.roots()if abs(t.imag)<1.e-7 and t.real>0]:
   if D(k)<=0:continue
   val=B(k)/np.sqrt(D(k))
   if val>best:
    best=val
    if mode=='band':
     l=m-val*se;u=m+val*se;v=None
    else:
     v=np.array([f(k)for f in V]);v-=np.mean(v);v*=B(k)/(v@v)
     l=m+Z[:,::-1]@v;u=m+Z@v
    y0=l[ids[0]];y1=u[ids[1]]
    z=x/(k+x);a=(y1-y0)/(z[ids[1]]-z[ids[0]]);c=y0-a*z[ids[0]]
    delta=np.maximum(l-(a*z+c),a*z+c-u)
    witness=dict(ids=ids,ratio=val,k=k,A=a,c=c,v=v,dev=delta)
 return witness
if __name__=='__main__':
 for key in source():
  for drop in [False,True]:
   x,Y=table(key,drop)
   for mode in ('band','pair'):
    q=diagnostics(x,Y,mode)
    print(key,drop,mode,q['ratio'],q['k'],q['ids'],q['v'],np.round(q['dev'],6))
