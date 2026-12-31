"""Distance of tabulated intervals to four nested shape families. Independent verifier: verify.py."""
import os,sys
sys.path.insert(0,os.path.abspath('../../.research-deps'))
import numpy as np
from scipy.optimize import linprog,minimize_scalar
from pathlib import Path
import math,json,itertools,csv
from fractions import Fraction as F
from itertools import combinations
def rf(x):return F(format(x,'.16g'))
Z=F(0)
def parameters(data):return tuple([F(v)for v in data[t]]for t in ('x','l','u'))
def basics(x,l,u):
 idx=list(range(len(x)))
 mono=max([Z]+[(l[i]-u[j])/2 for i,j in combinations(idx,2)])
 conc=max([mono]+[(l[i]+(l[k]-l[i])*(x[j]-x[i])/(x[k]-x[i])-u[j])/2 for i,j,k in combinations(idx,3)])
 return mono,conc
def upper(x,l,u,base,terms):
 def val(z):
  return base+sum(A*z/(1 if k=='inf'else k+z)for k,A in terms)
 hi=max([Z]+[max(li-val(z),val(z)-ui)for z,li,ui in zip(x,l,u)])
 return dict(hi=str(hi),base=str(base),terms=[[str(k),str(A)]for k,A in terms])
def single(x,l,u):
 # Solve in transformed parameters d=K/(xmax+K), p=a/(xmax+K), q=b*xmax/(xmax+K).
 # Fixed e gives linear inequalities after multiplying by the positive denominator.
 scale=max(u)-min(l);offset=min(l);T=x[-1]
 t=np.asarray([float(z/T)for z in x])
 L=np.array([float((z-offset)/scale)for z in l]);U=np.array([float((z-offset)/scale)for z in u])
 I,J=np.triu_indices(len(t),1)
 def feasible(e):
  # q bounded above and below by all pairs of nodes.
  lo=L-e;hi=U+e;dif=t[J]-t[I]
  al=(lo[J]*t[J]-hi[I]*t[I])/dif
  bl=(lo[J]*(1-t[J])-hi[I]*(1-t[I]))/dif
  ah=(hi[J]*t[J]-lo[I]*t[I])/dif
  bh=(hi[J]*(1-t[J])-lo[I]*(1-t[I]))/dif
  v=bl[:,None]-bh;w=ah-al[:,None]
  if np.any((v==0)&(w<0)):return
  a=max(0.,np.max(w[v<0]/v[v<0],initial=0.))
  b=min(1.,np.min(w[v>0]/v[v>0],initial=1.))
  if a>b or b<=0 or a>=1:return
  if max(lo)<=min(hi):return 0.,0.,(max(lo)+min(hi))/2
  d=(a+b)/2
  q=(np.max(al+bl*d)+np.min(ah+bh*d))/2
  den=d+(1-d)*t
  p=(np.max(lo*den-q*t)+np.min(hi*den-q*t))/2
  if q*d<=p*(1-d):return
  return d,q,p
 low=0.;high=1.
 for _ in range(38):
  e=(low+high)*.5
  if feasible(e) is not None:high=e
  else:low=e
 low=max(Z,rf(low)-F(1,10**9))*scale
 d,q,p=map(rf,feasible(high+1e-10))
 if d==0:out=upper(x,l,u,offset+p*scale,[])
 else:
  K=d*T/(1-d);A=scale*(q/(1-d)-p/d)
  out=upper(x,l,u,offset+scale*p/d,[(K,A)])
 out['lo']=str(low)
 return out
def negative_min(w,t):
 # A numerical pricing heuristic. Positivity of its final output is checked independently.
 grid=np.r_[0.,np.geomspace(max(1e-16,t[0]*1e-6),1,420)]
 vals=(w[:,None]/(t[:,None]+(1-t[:,None])*grid)).sum(axis=0)
 best=int(vals.argmin())
 v,p=vals[best],grid[best]
 for i in np.flatnonzero((vals[1:-1]<vals[:-2])&(vals[1:-1]<=vals[2:]))+1:
  r=minimize_scalar(lambda z:(w/(t+(1-t)*z)).sum(),bounds=[grid[i-1],grid[i+1]],method='bounded',options={'xatol':1e-16})
  if r.fun<v:v,p=r.fun,r.x
 return v,p
def mixture(x,l,u):
 n=len(x);T=x[-1];m=x[0];scale=max(u)-min(l);offset=min(l)
 z=np.array([float(t/T)for t in x[1:]])
 r=np.array([float((t-m)/(T-m))for t in x[1:]])
 L=np.asarray([float((q-offset)/scale)for q in l]);U=np.asarray([float((q-offset)/scale)for q in u])
 P=list(np.r_[0.,np.geomspace(max(z[0]/4,1e-11),1.,48)])
 for _ in range(80):
  p=np.asarray(P)
  G=r[:,None]/(z[:,None]+(1.-z[:,None])*p)
  M=np.column_stack([np.ones(n),np.vstack([np.zeros(len(P)),G])])
  A=np.column_stack([np.vstack([M,-M]),-np.ones(2*n)])
  R=linprog(np.r_[np.zeros(M.shape[1]),1.],A_ub=A,b_ub=np.r_[U,-L],
   bounds=[(None,None)]+[(0,None)]*M.shape[1],method='highs-ds',
   options={'presolve':False,'primal_feasibility_tolerance':1.e-10,'dual_feasibility_tolerance':1.e-10})
  if not R.success:raise ArithmeticError(R.message)
  if R.fun<1.e-11:
   w=np.zeros(n);v=0.;break
  w=R.ineqlin.marginals[n:]-R.ineqlin.marginals[:n]
  v,t=negative_min(w[1:]*r,z)
  if v>=-2e-10 or t in P:break
  P.append(t)
 a=offset+scale*rf(R.x[0]);terms=[]
 for t,weight in zip(P,R.x[1:-1]):
  if weight<=0:continue
  mass=scale*rf(weight)
  if t==1:
   k='inf';coef=mass/(T-m);a-=coef*m
  else:
   k=T*rf(t)/(1-rf(t))if t>0 else x[1]/10**14
   coef=mass*(T+k)*(m+k)/((T-m)*k);a-=mass*(T+k)*m/((T-m)*k)
  terms.append((k,coef))
 out=upper(x,l,u,a,terms)
 support=[rf(q)for q in w]
 support[0]=-sum(support[1:])
 support[-1]+=rf(max(0.,-v))+F(1,10**10)
 support[0]=-sum(support[1:])
 lo=-sum(max(a*y,a*z)for a,y,z in zip(support,l,u))/sum(map(abs,support))
 out.update(lo=str(max(Z,lo)),weights=list(map(str,support))if lo>0 else [])
 return out
def solve(v):
 x,l,u=parameters(v);mono,conc=basics(x,l,u)
 s=single(x,l,u);mix=mixture(x,l,u)
 if F(mix['hi'])>F(s['hi']):
  mix.update({k:s[k]for k in ('hi','terms','base')})
 s['lo']=str(max(F(s['lo']),F(mix['lo'])))
 return dict(mono=dict(exact=str(mono)),concave=dict(exact=str(conc)),single=s,mix=mix)
def dump(name,d):Path(name).write_bytes((json.dumps(d,indent=1)+'\n').encode())
def run():
 d=json.loads(Path('data.json').read_bytes());results={}
 for k,v in d.items():
  try:r=results[k]=solve(v)
  except Exception:print('issue',k);raise
  x,l,u=parameters(v)
  gap=max((F(r[t]['hi'])-F(r[t]['lo']))/(max(u)-min(l))for t in ['single','mix'])
  if '__'not in k or gap>F(1,10**6):
   print(k,*[round(float(F(r[t][z])),8)for t,z in [('mono','exact'),('concave','exact'),('mix','lo'),('mix','hi'),('single','lo'),('single','hi')]],'nterm',len(r['mix']['terms']),'gap %.2g'%float(gap))
 dump('results.json',results)
if __name__=='__main__':run()
