"""Independent rectangle calculations for historical figures. No assay models inferred."""
import sys,os,math,csv,json
sys.path.insert(0,os.path.abspath('../../.research-deps'))
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
def boxes(v,e):
 x=np.asarray(v['x']);y=np.asarray(v['y']);s=v['decade']
 if s:
  xl=10**((x-x.max()-e)/s);xh=10**((x-x.max()+e)/s)
 else:
  xl=np.maximum(0,x-e)/x.max();xh=(x+e)/x.max()
 return xl,xh,(y-e)/v['height'],(y+e)/v['height']
def solve(v,e,h=1.,offset=True):
 l,u,low,high=boxes(v,e)
 if not ((u[0]<l[-1]) and (high[0]<low[-1])):raise ValueError("No separated pair at endpoints")
 # With d=1-c, optimize an interior denominator. Use original ordinates to check each witness.
 z=np.r_[l,u]**h;t=np.r_[high,low]
 sign=np.repeat([1.,-1.],len(l))
 A=np.column_stack([np.ones(len(z)),z,t*(1-z),np.zeros(len(z))])*sign[:,None]
 A=np.vstack((A,[[0,0,1,1],[0,0,-1,1]]))
 b=np.r_[t*sign,1,0]
 r=linprog([0,0,0,-1],A_ub=A,b_ub=b,bounds=[(None,None)if offset else(0,0),(None,None),(0,1),(0,.5)],method='highs',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
 if not r.success:
  if r.status==2:return None
  r=linprog([0,0,0,-1],A_ub=A,b_ub=b,bounds=[(None,None)if offset else(0,0),(None,None),(0,1),(0,.5)],method='highs-ipm',options={'presolve':False})
  if not r.success and r.status==2:return None
  if not r.success:raise RuntimeError(r.message)
 a,b,c,q=r.x;d=1-c
 if min(c,d)<1e-10:return None
 assert b*d>a*c
 pred=lambda x:(a+b*x**h)/(d+c*x**h)
 residual=max((pred(l)-high).max(),(low-pred(u)).max())*v['height']
 if residual>1e-4:return None
 return [float(k)for k in [a,b,c,h,residual]]
def minbox(v,off):
 hi=v['e'];lo=0.
 while not solve(v,hi,1,off):hi*=1.5
 for _ in range(16):
  mid=(lo+hi)/2
  if solve(v,mid,1,off):hi=mid
  else:lo=mid
 return [lo,hi]
def mono(v,e):
 l,u,y,z=boxes(v,e)
 i=np.searchsorted(u,l,side='right')-1
 prev=np.maximum.accumulate(y)
 margin=np.where(i>=0,prev[i]-z,-np.inf)
 k=int(margin.argmax());j=int(np.argmax(y[:i[k]+1]))
 if margin[k]<0:return None
 return [j,k,float(margin[k]*v['height'])]
def hb(v):
 e=v['e']
 if mono(v,e):return dict(status='order',pair=mono(v,e))
 def can(h):return solve(v,e,h)
 seed=next((h for h in [1.,v.get('seed',1.1),1.2,1.5,.9,.8,.6,2.,2.5,3.,.4]+list(np.arange(.25,3.5,.025))if can(h)),None)
 if seed is None:return dict(status='unknown')
 bounds=[]
 for trial in [.25,3.5]:
  a=seed;b=trial
  if can(b):
   bounds.append([float(b),None,can(b)]);continue
  for _ in range(17):
   mid=(a+b)/2
   if can(mid):a=mid
   else:b=mid
  bounds.append([float(a),float(b),can(a)])
 return dict(status='fit',bounds=bounds,witness=can(seed))
