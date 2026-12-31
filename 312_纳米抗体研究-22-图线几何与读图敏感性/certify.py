"""Search for constructive upper and lower bounds on published curve geometry.
The search is numerical; verify.py checks exported claims without using this file.
"""
import sys,os
sys.path.insert(0,os.path.abspath('../../.research-deps'))
import math,json,itertools,hashlib
from pathlib import Path
import numpy as np
from scipy.optimize import linprog,brentq
from dataclasses import dataclass
from itertools import combinations
def data(include=True):
 f=Path('source/reference.json')
 if hashlib.sha256(f.read_bytes()).hexdigest()!='fbe631d002377720c4a8cf2428a17e6d37a0c1da9a594a0da0276c89a5351aa8':
  raise ValueError('reference source changed')
 d=json.loads(f.read_bytes())
 if include and Path('source/met.json').exists():d.update(json.loads(Path('source/met.json').read_bytes()))
 # Explicitly drop all previous model seeds, slope estimates and the selection record.
 return {k:{j:v[j]for j in ('x','y','decade','e')}for k,v in d.items()}
def support(proof):
 if proof['type']=='pair':return set(proof['indices'])
 return {i for cut in proof.get('cuts',[])for i,role in cut['endpoints']}
def one_minus_exp(x):
 return -math.expm1(x) if x<0 else 0.
@dataclass
class Cut:
 tags:tuple
 logx:tuple
 r:float
 @property
 def upper(self):
  return len(self.tags)==4 and self.tags[0][1]=='U'
 def value(self,h):
  # Positive = infeasible. 'upper' excludes h' >= h. Other signs exclude h' <= h.
  x,y,z=self.logx[:3]
  if h==0: p=1. if x==-math.inf else (y-x)/(z-x)
  else:p=one_minus_exp(h*(x-y))/one_minus_exp(h*(x-z))
  if len(self.tags)==3:
   return (self.r-p) if self.tags[0][1]=='U'else (p*math.exp(h*(y-z))-self.r)
  t=self.logx[3]
  q=(t-z)/(t-y) if h==0 else one_minus_exp(h*(z-t))/one_minus_exp(h*(y-t))
  res=self.r-p*q*math.exp(h*(y-z))
  return res if self.upper else -res
 def edge(self):
  if self.upper and self.value(0.)>0:return 0.
  hi=1.
  while (self.value(hi)<0 if self.upper else self.value(hi)>0):
   hi*=2
   if hi>1e7:raise ArithmeticError('failed cut bracketing')
  return float(brentq(self.value,0.,hi,xtol=1e-13))
 def emit(self,h):
  if self.value(h)<=1e-14:raise ArithmeticError(('weak cut',h,self.value(h)))
  return dict(h=h,endpoints=[[int(i),s]for i,s in self.tags])
def intersect(first,second):
 # A four-endpoint upper cut may already reject the h down to zero limit.
 if first is None:return None
 if first.value(0)>1e-12:return {'type':'cuts','cuts':[first.emit(0.)]}
 if second is None:return None
 a=first.edge();b=second.edge()
 if b-a<1.e-10:return None
 h=float((a+b)/2)
 if min(first.value(h),second.value(h))<2e-13:return None
 return {'type':'cuts','cuts':[first.emit(h),second.emit(h)]}
class Profile:
 def __init__(self,record):
  x=np.asarray(record['x'],dtype=float);y=np.asarray(record['y'],dtype=float)
  if len(x)!=len(y)or len(x)<2 or np.any(np.diff(x)<0)or not np.isfinite(x+y).all():
   raise ValueError('Need sorted display coordinates')
  self.x=x;self.y=y;self.s=float(record['decade']);self.n=len(x)
  self.scale=max(1.,np.ptp(y));self.calls=0
 def set(self,e):
  self.e=e
  x=np.r_[self.x-e,self.x+e]
  self.axis=x if self.s else np.maximum(x,0.)
  if self.s:self.z=(self.axis-self.x.max())*math.log(10)/self.s
  else:
   with np.errstate(divide='ignore'):self.z=np.log(self.axis/self.x.max())
  self.yv=np.r_[self.y+e,self.y-e]/self.scale
  self.sign=np.repeat([1.,-1.],self.n)
 def order(self):
  # Strict gap only. Rounding cases near equality are delegated to a different trial.
  d=self.n;u=self.axis[d:];l=self.axis[:d]
  i=np.searchsorted(u,l-1e-10,side='left')-1
  prev=np.maximum.accumulate(self.y)
  margin=np.where(i>=0,prev[i]-self.y-2*self.e,-np.inf)
  j=int(margin.argmax())
  if margin[j]>1e-10:
   r=int(self.y[:i[j]+1].argmax())
   return dict(type='pair',indices=[r,j])
 def cuts(self,indices):
  order=sorted(indices,key=lambda i:self.z[i])
  for k in (3,4):
   for item in combinations(order,k):
    sym=tuple((int(i%self.n),'U'if i<self.n else'L')for i in item)
    if any(a[1]==b[1]for a,b in zip(sym,sym[1:])):continue
    tx=tuple(float(self.z[i])for i in item)
    ty=tuple(float(self.yv[i])for i in item)
    if any(a>=b for t in [tx,ty]for a,b in zip(t,t[1:])):continue
    r=(ty[1]-ty[0])/(ty[2]-ty[0])
    if k==4:r*=(ty[3]-ty[2])/(ty[3]-ty[1])
    yield Cut(sym,tx,r)
 def oracle(self,h):
  self.calls+=1
  z=np.exp(h*self.z);t=self.yv
  A=np.column_stack([self.sign,z*self.sign,t*(1-z)*self.sign,np.ones(len(t))])
  b=t*self.sign
  pars=dict(c=[0.,0.,0.,-1.],A_ub=A,b_ub=b,bounds=[(None,None),(None,None),(0.,1.),(None,None)],
            method='highs-ds',options={'presolve':False,'primal_feasibility_tolerance':1.e-9,'dual_feasibility_tolerance':1.e-9})
  r=linprog(**pars)
  if not r.success:return 'unknown',None
  if r.x[3]>1e-12:
   # If the LP settles at a limiting denominator, choose a finite interior value.
   a,b,c,m=r.x
   c=min(max(c,1.e-13),1-1.e-13)
   if b*(1-c)>a*c and min(t*self.sign-A[:,:3]@np.array([a,b,c]))>1e-13:
    return 'yes',dict(h=float(h),a=float(a*self.scale),b=float(b*self.scale),c=float(c))
  idx=np.flatnonzero(r.ineqlin.marginals<-1e-12)
  failed=[g for g in self.cuts(idx)if g.value(h)>1.e-13]
  if not failed:
   # Numerical degeneracies: consider additional active constraints, but never
   # decide by a missing feasible point.
   more=np.argsort(r.slack)[:10]
   failed=[g for g in self.cuts(sorted(set(more).union(idx)))if g.value(h)>1.e-13]
  if not failed:return 'unknown',None
  return 'cut',max(failed,key=lambda g:g.value(h))
 def decide(self,e,unit=False):
  self.set(e)
  p=self.order()
  if p:return 'no',p
  h=1.;hi=math.inf;lo=0.;L=U=None
  for step in range(60):
   mode,res=self.oracle(h)
   if mode!='cut':return mode,res
   if unit:return 'no',dict(type='cuts',cuts=[res.emit(1.)])
   if res.upper:
    U=res;hi=U.edge()
   else:L=res;lo=L.edge()
   conflict=intersect(U,L)
   if conflict:return 'no',conflict
   if hi-lo<1e-11:return 'unknown',None
   h=(lo+hi)/2 if math.isfinite(hi)else lo*1.03+.03
  return 'unknown',None
 def shrink(self,proof,unit=False):
  if proof['type']!='cuts':return proof
  indices=sorted(support(proof))
  pool=list(self.cuts(indices+[i+self.n for i in indices]))
  for size in range(3,len(indices)):
   for sub in combinations(indices,size):
    active=[g for g in pool if all(i in sub for i,s in g.tags)]
    if unit:
     for g in active:
      if g.value(1.)>1e-11:return dict(type='cuts',cuts=[g.emit(1.)])
     continue
    up=[g for g in active if g.upper]
    dn=[g for g in active if not g.upper and g.value(0.)>1e-12]
    if not up:continue
    hi=min(up,key=lambda g:g.edge())
    lo=max(dn,key=lambda g:g.edge(),default=None)
    p=intersect(hi,lo)
    if p:return p
  return proof
 def bracket(self,start,unit=False,tol=.00065):
  lo=0.;proof=dict(type='nonnegative');hi=start
  for _ in range(20):
   state,w=self.decide(hi,unit)
   if state=='yes':break
   if state=='no':lo,proof=hi,w
   hi=2*hi
  else:raise ArithmeticError('no upper')
  for _ in range(48):
   if hi-lo<tol:break
   for q in (.5,.43,.57,.29,.71,.17,.83,.08,.92):
    mid=lo+(hi-lo)*q
    state,res=self.decide(mid,unit)
    if state=='no':
     lo,proof=mid,res
     break
    if state=='yes':
     hi,w=mid,res
     break
   else:break
  self.set(lo)
  proof=self.shrink(proof,unit)
  return dict(lo=lo,hi=hi,witness=w,proof=proof)
 def monotone(self):
  # A linear-axis rectangle must reach the nonnegative domain.
  origin=0. if self.s else max(0.,-float(self.x[0]))
  best=origin;ij=None
  for j in range(1,self.n):
   d=np.minimum(self.x[j]-self.x[:j],self.y[:j]-self.y[j])/2.
   i=int(d.argmax())
   if d[i]>best:best=float(d[i]);ij=[i,j]
  return dict(infimum=best,pair=ij,origin=origin)
def dump(path,o):
 Path(path).write_text(json.dumps(o,indent=2,allow_nan=False)+'\n',encoding='utf8')
def run():
 rec=data()
 dump('source/all.json',rec)
 out={};mono={}
 for k,v in rec.items():
  p=Profile(v)
  mono[k]=p.monotone()
  print(k,len(v['x']),round(mono[k]['infimum'],4),end=' ',flush=True)
  out[k]={}
  for m in ('hill','unit'):
   b=p.bracket(v['e'],m=='unit')
   out[k][m]=b
   print(m,round(b['lo'],5),round(b['hi'],5),round(b['witness']['h'],6),len(support(b['proof'])),p.calls,end=' ',flush=True)
  print(flush=True)
 dump('bounds.json',out);dump('monotone.json',mono)
if __name__=='__main__':run()
