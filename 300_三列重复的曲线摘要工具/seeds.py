"""Numerical seeds only. No proof depends on the numerical optimizer converging."""
import sys
sys.path.insert(0,'../../.research-deps')
from reader import *
from restore import data,samplegram
import numpy as np
from scipy.optimize import minimize
def prepare(R):
 a=np.array(R,float);y=a[:,1:];x=a[:,0];m=y.mean(axis=1);d=y-m[:,None]
 return x,m,d@d.T
def gain(x,mu,G,p,h):
 # p=log(K/x_n); same normalized directions as the proof
 lx=np.log(x[-1]/x)
 s=1/(1+np.exp(-p*h))
 V=1/(1+np.expm1(lx*h)*s)
 U=V*np.expm1(-h*(lx[0]-lx))/np.expm1(-h*lx[0])
 a=U-U.mean()
 return 3*(a@mu)**2/(a@a)+(V@G@V)/(V@V)
def seed(x,mu,G):
 L=np.log(x[0]/x[-1]);best=[]
 scale=3*np.sum((mu-mu.mean())**2)+np.trace(G)
 def score(z):return -gain(x,mu,G,*z)/scale
 points=[]
 for a in np.linspace(L-3,3,21):
  for h in [1.,1.5,2.]:points.append((score([a,h]),a,h))
 for v,a,h in sorted(points)[:5]+[min(z for z in points if z[2]==r)for r in [1.,2.]]:
  result=minimize(score,[a,h],bounds=[(L-20,20),(1,2)],method='L-BFGS-B',options={'ftol':1e-15,'gtol':1e-10})
  p,h=result.x;best.append((score([p,h]),p,h))
 _,p,h=min(best)
 return [float(p),float(h),float(x[-1]*np.exp(p))]
def run():
 out={}
 for k,R in data().items():
  x,mu,G=prepare(R)
  v=seed(x,mu,G);c=seed(x,mu,G*0)
  out[k]=dict(file=v,common=c)
  if k in ['X7','X8','X9','R4D1','T32','U2']:print(k,v,c)
 print(Counter(('boundary'if u['file'][1]in (1.,2.)else 'inside')for u in out.values()))
 dump('seeds',out)
if __name__=='__main__':run()
