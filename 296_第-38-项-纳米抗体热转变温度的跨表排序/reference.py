"""Joint optical fit sets a feasible reference and an exponent scale."""
import os
for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[k]='1'
import sys
from pathlib import Path
if Path('../../.research-deps/scipy').exists():sys.path.insert(0,'../../.research-deps')
import numpy as np
from scipy.optimize import least_squares,nnls
from scipy.special import expit
import hashlib,csv,sys
from pathlib import Path
import json
K=273.15
def mats(x,t,H):
 w=(x-x[0])/(x[-1]-x[0])
 E=H*(x-t)/((x+K)*(t+K))
 a=expit(-E);b=expit(E)
 return np.array([a*(1-w),a*w,b*(1-w),b*w]).T
def fit(x,y):
 def calc(q):
  t,k=q[0],np.exp(q[1])
  A=mats(x,t,k*(K+t)**2)
  C=np.linalg.lstsq(A,y,rcond=1e-13)[0]
  for j in range(2):
   if C[:,j].min()<1e-6:C[:,j]=1e-6+nnls(A,y[:,j]-1e-6)[0]
  return A@C-y,C
 def err(q):return calc(q)[0].ravel()
 def fit1(t,k):
  return least_squares(err,[t,np.log(k)],bounds=([x[0],np.log(.02)],[x[-1],np.log(5)]),max_nfev=350,x_scale=[5,1],ftol=3e-11,xtol=3e-11,gtol=3e-11)
 R=[fit1(x[0]+u*np.ptp(x),k)for u in (.25,.5,.75)for k in (.18,.55,1.6)]
 b=min(R,key=lambda v:v.cost);t=b.x[0];k=np.exp(b.x[1]);e,p=calc(b.x)
 ratios=y[:,1]/y[:,0];f=e+y
 errors=[*np.max(abs(e/y),0),max(abs(f[:,1]/f[:,0]/ratios-1))]
 onedge=min(t-x[0],x[-1]-t)<1e-4 or k<.02001 or k>4.999 or p.min()<1.001e-6
 return [t,k,k*(t+K)**2,*errors,max(.01,1.05*max(errors)),int(onedge),int(b.success),sum(abs(r.x[0]-t)<.001 for r in R),sum(not r.success for r in R),*p.T.ravel()]
def main():
 src=Path('source/raw.json')
 assert hashlib.sha256(src.read_bytes()).hexdigest()=='248aaf2ffece4306ff4801c1bccabdd53f0e278249ae4069f2d62c8574c76380'
 raw=json.loads(src.read_bytes())
 out=[]
 for r in raw:
  x=np.array(r['X']);y=np.array([r['A'],r['B']]).T
  for window in ['all','local','reported']:
   mask=(abs(x-t)<=15)if window=='local'else ((abs(x-r['reported'])<=15)if window=='reported'else(x>0))
   X=x[mask];Y=y[mask]/y[mask].mean(axis=0)
   t,k,H,e1,e2,e3,d,edge,ok,starts,fail,*params=fit(X,Y)
   print(r['id'],window,len(X),round(t,4),round(k,4),round(max(e1,e2,e3),5),edge,ok,starts,fail)
   out.append(dict(id=r['id'],w=window,n=len(X),t=t,H0=H,k=k,e330=e1,e350=e2,er=e3,edge=edge,ok=ok,starts=int(starts),fail=fail,X=X.tolist(),A=Y[:,0].tolist(),B=Y[:,1].tolist()))
 p=Path('source/observations.json')
 p.write_text(json.dumps(out,separators=(',',':'),allow_nan=False),encoding='utf8')
 print(hashlib.sha256(p.read_bytes()).hexdigest())
if __name__=='__main__':main()
