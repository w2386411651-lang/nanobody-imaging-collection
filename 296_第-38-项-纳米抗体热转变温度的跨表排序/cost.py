"""Upper witnesses and a continuous lower proof for fixed-temperature assignment costs."""
import os,sys,csv,json,math
from pathlib import Path
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
if Path('../../.research-deps/scipy').exists():sys.path.insert(0,'../../.research-deps')
import numpy as np
from scipy.special import expit
from scipy.optimize import linprog
K=273.15; EPS=1e-7
def solve(c,A,b,bd):
 return linprog(c,A,b,bounds=bd,method='highs-ds',options=dict(dual_feasibility_tolerance=1e-9,primal_feasibility_tolerance=1e-9))

from concurrent.futures import ProcessPoolExecutor
from scipy.optimize import minimize_scalar
records=json.loads(Path('source/observations.json').read_bytes())
raw=json.loads(Path('source/raw.json').read_bytes())
class Case:
 def __init__(self,v,t):
  self.x=x=np.array(v['X']);A=np.array(v['A']);B=np.array(v['B'])
  self.y=np.array([A,B,B/A]);self.l,self.r=x[0],x[-1]
  self.h=v['H0'];self.n=n=len(x);self.m=t;self.full=np.arange(3*n)
  self.rate=self.h*(x-t)/((x+K)*(t+K))
  self.pool=set((np.rint(np.linspace(0,n-1,17)).astype(int)[:,None]+n*np.arange(3)).ravel().tolist())
  self.w=np.repeat(np.array([A,B,B]),2,axis=0).ravel()
  self.best=dict(err=1)
 def vectors(self,d):
  n=self.n;u=(self.x-self.l)/(self.r-self.l)
  Z=np.c_[1-u,u];O=Z*0
  V=[];C=[]
  for j,y in enumerate(self.y):
   for sign in (-1,1):
    lim=y*(1+sign*d)
    a=[np.c_[Z,O],np.c_[O,Z],np.c_[-Z*lim[:,None],Z]][j]
    V.append(sign*a)
    C.append(sign*((a.sum(axis=1)*EPS)-(lim if j<2 else 0.)))
  return np.vstack(V),np.concatenate(C)
 def rows(self,ids):
  return ((ids//self.n*2*self.n+ids%self.n)[:,None]+np.array([0,self.n])).ravel()
 def checks(self,ids,k,m,p):
  x=self.x;u=(x-self.l)/(self.r-self.l)
  b=expit(self.h*k*(x-m)/((m+K)*(x+K)))
  z=np.array([(1-b)*(1-u),(1-b)*u,b*(1-u),b*u])
  A,B=p.reshape(2,4)@z;R=np.array([A,B,B/A])/self.y-1
  return float(np.max(abs(R.ravel()[ids]),initial=0)),float(np.max(abs(R)))

 def fitk(self,k):
  p=np.tile(expit(k*self.rate),6);q=np.tile(expit(-k*self.rate),6)
  d=0.;ids=np.array(sorted(self.pool))
  for it in range(6):
   V,C=self.vectors(d)
   P=np.c_[V*q[:,None],V*p[:,None],-self.w]
   for r in range(10):
    ix=self.rows(ids)if r<9 else np.arange(6*self.n)
    sol=solve([0]*8+[1],P[ix],-C[ix],[(0,None)]*8+[(-1,None)])
    if not sol.success:return 1.
    loss=(P@sol.x+C)/self.w
    if loss.max()<1e-8 or r==9:break
    j=np.argsort(-loss)[:15];ids=np.union1d(ids,j//(2*self.n)*self.n+j%self.n)
   j=ix[sol.ineqlin.marginals<-1e-10]
   self.pool.update((j//(2*self.n)*self.n+j%self.n).tolist())
   coef=np.maximum(sol.x[:8],0).reshape(2,2,2).transpose(1,0,2).ravel()+EPS
   err=self.checks(self.full,k,self.m,coef)[1]
   if err<self.best['err']:
    self.best=dict(k=float(k),coef=coef.tolist(),err=err)
   if abs(sol.x[-1])<1e-7:break
   d+=sol.x[-1]
  return err
def envelope(C,ix,sign,cut,a,b):
 # sign=-1: exclude m <= cut; sign=+1: swap states, exclude m >= cut.
 x=C.x[ix%C.n];V=C.V[ix];z=C.C[ix]
 d=-sign*C.h*(x-cut)/((x+K)*(cut+K))
 # p(h)=logistic(d*h). At both endpoints return lower linear envelopes for all columns.
 pc=expit(d*((a+b)/2));g=d*pc*expit(-d*((a+b)/2))
 D=[]
 for h in [a,b]:
  p=expit(d*h);q=expit(-d*h);tp=pc+g*(h-(a+b)/2);tq=expit(-d*((a+b)/2))-g*(h-(a+b)/2)
  def lower(v,f,t):
   return v*np.where(v>=0,np.minimum(f,t)[:,None],np.maximum(f,t)[:,None])
  D.append(np.column_stack([lower(V,q,tq),lower(V,p,tp),z]))
 return D
def certify(C,ix,sign,cut,a,b):
 # Dual: two nonnegative weight vectors. Require both boundary blocks and the cross terms >=0.
 A,B=envelope(C,ix,sign,cut,a,b)
 # scale each column. Use relative margins in addition to an absolute margin on all nontrivial columns.
 scale=np.maximum(np.max(abs(A),axis=0),np.max(abs(B),axis=0))
 scale[scale==0]=1.
 A=A/scale;B=B/scale
 # no rounding budget needed for identically zero elements
 A-=np.where(A!=0,1e-9+1e-8*abs(A),0)
 B-=np.where(B!=0,1e-9+1e-8*abs(B),0)
 Z=np.zeros_like(A)
 M=np.block([[A,Z,B],[Z,B,A]])
 # columns 8 and 17 enforce positive constant coefficients. The remaining columns must be nonnegative.
 c=np.zeros(27);c[8]=c[17]=-1.
 r=solve(c,M,np.ones(len(M)),(0,None))
 if not r.success:return None
 y=-r.ineqlin.marginals.reshape(2,-1)
 if np.any(y< -1e-8):return None
 y=np.maximum(y,0);y[y<max(1e-10,y.max()*1e-11)]=0
 A,B=envelope(C,ix,sign,cut,a,b)
 for j,(P,Q) in enumerate(((A,Z),(Z,B),(B,A))):
  v=y[0]@P+y[1]@Q;w=y[0]@abs(P)+y[1]@abs(Q)
  if np.any(v<1e-11*w)or (j<2 and v[-1]<=0):return None
 idx=np.flatnonzero(np.max(y,axis=0)>0)
 return [float(a),float(b),[[int(ix[k]),float(y[0,k]),float(y[1,k])]for k in idx]]

def make(arg):
 j,t,tol=arg;v=records[j];C=Case(v,t);ts=str(t)
 f=Path('proofs')/(v['w']+'_'+str(v['id'])+'_'+ts+'.json')
 if f.exists()and json.loads(f.read_bytes())['tol']<=tol:return
 grid=np.linspace(.5,2,9)
 a=np.array([C.fitk(k)for k in grid]);i=a.argmin()
 minimize_scalar(C.fitk,method='bounded',bounds=(grid[max(0,i-1)],grid[min(8,i+1)]),options=dict(xatol=.0004))
 for turn in range(6):
  ub=C.best['err']+2e-8;lo=ub-tol
  assert lo>0
  C.V,C.C=C.vectors(lo)
  stack=[(.5,2.,0)];parts=[];failed=[];nodes=0
  while stack:
   a,b,depth=stack.pop();mid=(a+b)/2;nodes+=1
   res=certify(C,C.rows(np.array(sorted(C.pool))),-1,t,a,b)
   if res:parts.append(res);continue
   if depth>=3:
    C.fitk(mid)
    if C.best['err']<lo+.1*tol:break
    res=certify(C,C.rows(np.array(sorted(C.pool))),-1,t,a,b)
    if res:parts.append(res);continue
   if depth>=17 or nodes>500:
    failed.append([a,b]);break
   stack.extend([(mid,b,depth+1),(a,mid,depth+1)])
  else:break
 if failed or stack or C.best['err']<lo:
  return ('failed',j,t,lo,C.best['err'],failed[:2],len(parts))
 result=dict(w=v['w'],id=v['id'],m=t,tol=tol,lower=lo,upper=C.best['err']+2e-8,witness=C.best,parts=parts)
 f.write_text(json.dumps(result,separators=(',',':'),allow_nan=False),encoding='utf8')
 return ('ok',j,t,round(lo,6),len(parts))
def tasks():
 for w in ('local','all','reported'):
  for lab in ['S2','NM','NB']:
   for j,v in enumerate(records):
    if v['w']!=w:continue
    for t in [r[lab]for r in raw]:yield (j,t,8e-5)
if __name__=='__main__':
 Path('proofs').mkdir(exist_ok=True)
 jobs=list(dict.fromkeys(tasks()))
 if 'small' in sys.argv:jobs=jobs[::37]
 def output(it):
  for j,z in enumerate(it):
   if z and (len(jobs)<20 or z[0]!='ok' or j%12==0):print(j,z,flush=True)
 if 'small'in sys.argv:output(map(make,jobs))
 else:
  with ProcessPoolExecutor(max_workers=6)as p:output(p.map(make,jobs))
