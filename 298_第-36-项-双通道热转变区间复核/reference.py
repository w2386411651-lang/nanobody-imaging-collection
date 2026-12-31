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
src=Path('source/numeric.npz')
assert hashlib.sha256(src.read_bytes()).hexdigest()=='9aa7adcd79c52ceae7c4c1029de6a8039527998611cdb638db901ee268653cfc'
z=np.load(src,allow_pickle=False)
K=273.15
def obs(i):
 g,l,h,v,b=map(int,z['m'+str(i)])
 x,a,d,r=z['r'+str(i)][:,max(l,v):min(h,b)+1]
 y=np.column_stack([a/a.mean(),d/d.mean()])
 return g,x,y,d/a,r,r*a.mean()/d.mean()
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
def save(name,h,D):
 with open(name+'.csv','w',encoding='utf-8-sig',newline='') as f:
  w=csv.writer(f,lineterminator='\n');w.writerow(h.split());w.writerows(D)
def read(name):
 with open(name+'.csv',encoding='utf-8-sig')as f:return list(csv.DictReader(f))
def run():
 D=[]
 for i in range(1,95):
  g,x,y,a,r,_=obs(i)
  full=z['r'+str(i)]
  D.append([i,g,len(x),x[0],x[-1],max(abs(full[2]/full[1]/full[3]-1)),max(abs(a/r-1)),*fit(x,y)])
  if i%20==0:print(i,flush=True)
 save('reference','id group n left right full_gap gap t k H e330 e350 eratio tol edge success concur failed a b c d e f g h',D)
 a=np.array(D)
 print(np.quantile(a[:,[2,5,6,7,8,13,14,15,16]], [0,.5,1],axis=0))
 print('edge',sum(a[:,14]),'converged',sum(a[:,15]),'tolerance>5%',sum(a[:,13]>.05))
if __name__=='__main__':run()
