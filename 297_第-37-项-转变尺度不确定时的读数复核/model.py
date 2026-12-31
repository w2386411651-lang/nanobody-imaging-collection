"""Feasible inner endpoints and supports for continuous-H interval certificates."""
import os,sys,csv,json,math
from pathlib import Path
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
if Path('../../.research-deps/scipy').exists():sys.path.insert(0,'../../.research-deps')
import numpy as np
from scipy.special import expit
from scipy.optimize import linprog
K=273.15; EPS=1e-7
def read(s):
 with open('source/'+s+'.csv',encoding='utf-8-sig')as f:return list(csv.DictReader(f))
refs=read('reference')
sparse=json.load(open('source/sparse.json'))
old=read('compression')
Z=np.load('source/numeric.npz',allow_pickle=False)
def get(i):
 g,l,h,a,b=Z['m'+str(i)]
 x,A,B,_=Z['r'+str(i)][:,max(l,a):min(h,b)+1]
 A=A/A.mean();B=B/B.mean()
 return x,np.array([A,B,B/A])
def solve(c,A,b,bd):
 return linprog(c,A,b,bounds=bd,method='highs-ds',options=dict(dual_feasibility_tolerance=1e-9,primal_feasibility_tolerance=1e-9))
class Case:
 def __init__(self,i,fix=False):
  self.i=i;v=refs[i-1];self.x,self.y=get(i)
  self.g=int(v['group']);self.n=n=len(self.x);self.l,self.r=map(float,self.x[[0,-1]])
  self.h=float(v['H']);self.ref=float(v['t']);self.d=.01 if fix else float(v['tol'])
  self.full=np.arange(3*n)
  self.sel=np.array(sorted((j-1)%3*n+k for j,k,_,_ in sparse[i-1]['points']),int)
  self.quad=np.rint(np.linspace(0,n-1,9)).astype(int);self.nine=np.concatenate([self.quad+j*n for j in range(3)])
  self.V,self.C=self.vectors(self.d);self.Vi,self.Ci=self.vectors(self.d-3e-8)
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
 def point(self,ids,k,direction,t=None):
  if t==None:t=self.ref
  n=self.n;x=self.x;H=self.h*k
  # scale denominator by (1-w)+w*E, w=logistic(H*(1/Tm-1/Tref))
  a=H*(x-t)/((x+K)*(t+K));p=expit(a);q=expit(-a)
  r0=self.rows(ids);v=self.Vi[r0];c=self.Ci[r0];z=p[r0%n];u=q[r0%n]
  P=np.column_stack((u[:,None]*v,z[:,None]*v,c*(z-u)))
  b=-u*c
  whi,wlo=expit(-a[[0,-1]])
  bd=[(0,None)]*8+[(wlo,whi)]
  sol=solve([0]*8+[direction],P,b,bd)
  if not sol.success:return None
  w=sol.x[-1]
  if not 1e-12<w<1-1e-12:
   if t==self.ref:return self.point(ids,k,direction,self.r if direction>0 else self.l)
   return None
  m=float(np.clip(1/(1/(t+K)+math.log(w/(1-w))/H)-K,self.l,self.r))
  raw=sol.x[:8].reshape(2,2,2).transpose(1,0,2).reshape(2,4)
  pp=np.column_stack([raw[:,:2]/(1-w),raw[:,2:]/w]).ravel()+EPS
  e,f=self.checks(ids,k,m,pp)
  if not (e<self.d-1e-10 and min(pp)>=EPS):
   if t==self.ref and abs(m-t)>.00001:return self.point(ids,k,direction,m)
   return None
  support=list(map(int,r0[sol.ineqlin.marginals<-1e-9]))
  return dict(m=m,k=float(k),coef=pp.tolist(),err=e,full=f,active=support)
 def sweep(self,ids,grid):
  sides=[None,None]
  for k in grid:
   for j,s in enumerate([-1,1]):
    if sides[j]and abs(sides[j]['m']-[self.l,self.r][j])<1e-8:continue
    v=self.point(ids,k,s)
    if v and (not sides[j] or s*(v['m']-sides[j]['m'])>0):sides[j]=v
  return sides
