"""Secondary numerical check. All x,y values read from panels.json.
For each fixed h set t=(K/g)^h and w=b*t. Effective signal is standardized.
Rows of slope r=(g/x)^h impose l*(1+r*t)<=A+w*r<=u*(1+r*t),
where A=a+b. In the moving-baseline case, amplitude positivity is enforced
by w<t*min(u). Numerical bisection of h and bounded optimization refine
changes seen on a grid only. The results are not continuous-domain proofs.
Run with Python -B, SciPy, NumPy. Only the listed panels are inputs.
"""
from pathlib import Path
import sys
sys.path.insert(0,'../../.research-deps')
from fractions import Fraction
from functools import lru_cache
from itertools import permutations
import json,math
import numpy as np
from scipy.optimize import minimize_scalar,linprog
from collections import Counter

N=128
styles={'main':(.17,2.5),'second':(.21,2.),'free':(.17,None)}
focus={('T32','main'),('P3_9','free'),('T42','second'),('T43','free'),('U2','free'),('U2','main'),('U4','second')}

def parse(v):return float(Fraction(v))
class Profile:
 def __init__(self,panel,mode,style):
  x=np.array([parse(x)for x,j,y in panel["rows"]])
  y=np.array([[parse(v)for v in y]for x,j,y in panel["rows"]])
  base=float(np.mean(y[0]))if style!='free'else float(y.min())
  if style!='free':assert x[0]==0
  scale=float(np.ptp(y))
  yy=(y[x>0]-base)/scale
  xx=x[x>0]
  self.g=float(np.sqrt(xx.min()*xx.max()))
  self.z=self.g/xx
  n,m=yy.shape
  self.mode=mode
  e,self.H=styles[style]
  if mode=='rank':yy=np.sort(yy,axis=1)
  low=yy-e;up=yy+e
  self.low=low;self.up=up
  self.u=float(up.min())
  i,j=np.where(~np.eye(n,dtype=bool))
  if mode=='all':
   a=low.max(axis=1)[i];b=up.min(axis=1)[j];I=i;J=j
  else:
   a=low[i].ravel();b=up[j].ravel();I=i.repeat(m);J=j.repeat(m)
  if self.H:
   p,q=np.indices((n,n)).reshape(2,-1)
   a=np.r_[a,low.max(axis=1)[p]];b=np.r_[b,self.H*up.min(axis=1)[q]]
   I=np.r_[I,p];J=np.r_[J,q]
  self.a=a;self.b=b;self.I=I;self.J=J
  self.t0=a-b;self.pos=I<J
 def interval(self,h):
  if self.H and self.u<=0:return None
  r=self.z**h
  u=r[self.I];v=r[self.J]
  a=self.t0;c=self.a*u-self.b*v
  so=None
  if not self.H:
   den=u-v
   a=a/den;c=c/den
   p=self.pos
   la=a[p];lc=c[p]
   ha=np.append(a[~p],0.);hc=np.append(c[~p],self.u)
   a=(la[:,None]-ha[None,:]).ravel()
   c=(lc[:,None]-hc[None,:]).ravel()
   so=len(ha)
  if ((c>=0)&(a>=0)&((a!=0)|(c!=0))).any():return None
  lower=((c<0)&(a>0))
  upper=(c>0)
  l=float((-a[lower]/c[lower]).max(initial=0.))
  t=float((-a[upper]/c[upper]).min(initial=np.inf))
  if t<l or t<=0:return None
  if so is not None:
   strict_a=a[so-1::so];strict_c=c[so-1::so]
   if ((strict_c>=0)&(strict_a>=0)).any():return None
   if l==t and max(strict_a+strict_c*l)>=0:return None
  return (self.g*l**(1/h),self.g*t**(1/h))
 def lp(self,h):
  # Alternate endpoint test on t,w and one intercept per trajectory. In 'all'
  # add every pair of extremes across distinct rows. For every pair, a
  # trajectory-specific intercept exists iff their two constraints overlap.
  r=self.z**h
  n,m=self.low.shape
  nvar=2+m
  eye=np.eye(nvar);unitT,unitW=eye[:2]
  A=[];B=[]
  for j,p in enumerate(r):
   for k in range(m):
    a,b=self.low[j,k],self.up[j,k]
    A.extend([a*p*unitT-p*unitW-eye[k+2],eye[k+2]+p*unitW-b*p*unitT])
    B.extend([-a,b])
  if self.mode=='all':
   for i,j in permutations(range(n),2):
    a,b=max(self.low[i]),min(self.up[j]);u,v=r[i],r[j]
    A.append((a*u-b*v)*unitT+(v-u)*unitW);B.append(b-a)
  if self.H:
   for i,j in permutations(range(m),2):
    A.append(eye[i+2]-self.H*eye[j+2]);B.append(0.)
  else:
   A.append(unitW-self.u*unitT);B.append(0.)
  A=np.array(A);B=np.array(B)
  scale=np.maximum(np.max(np.abs(A),axis=1),np.abs(B))
  scale=np.maximum(1.,scale/1000.)
  bounds=[(0,None),(0,0)if self.H else(None,None)]+[(None,None)]*m
  opt={'primal_feasibility_tolerance':1e-10,'dual_feasibility_tolerance':1e-10}
  vals=[]
  for flag in [1.,-1.]:
   ans=linprog(flag*unitT,A/scale[:,None],B/scale,bounds=bounds,method='highs-ds',options=opt)
   if ans.status==2:return None
   if ans.status==3 and flag==-1:vals.append(float('inf'));continue
   assert ans.status==0,ans.message
   vals.append(self.g*max(0.,float(ans.x[0]))**(1/h))
  return tuple(vals)
def runs(fun,n):
 grid=np.linspace(1.,2.,n+1)
 values=[fun(h)for h in grid]
 valid=[i for i,z in enumerate(values)if z is not None]
 groups=[]
 for j in valid:
  if not groups or groups[-1][-1]!=j-1:groups.append([j])
  else:groups[-1].append(j)
 def end(i,j):
  x,y=float(grid[i]),float(grid[j])
  for _ in range(38):
   w=(x+y)/2
   if fun(w) is not None:x=w
   else:y=w
  return x
 result=[]
 for p in groups:
  i,j=p[0],p[-1]
  start=end(i,i-1)if i>0 else 1.
  stop=end(j,j+1)if j<n else 2.
  xx=sorted(set([start,stop,*[float(grid[k])for k in p]]))
  if len(xx)<5:xx=sorted(set([*xx,*np.linspace(start,stop,7)]))
  vv=[fun(h)for h in xx]
  item={'h':[start,stop]}
  for side,sign in [(0,1),(1,-1)]:
   v=[sign*b[side]for b in vv]
   x,y=min(zip(v,xx))
   if x!=0 and math.isfinite(x):
    for idx in range(1,len(v)-1):
     if v[idx]<=min(v[idx-1],v[idx+1]) and v[idx]<max(v[idx-1],v[idx+1]):
      def score(t):
       p=fun(t)
       return sign*p[side]if p else math.inf
      opt=minimize_scalar(score,method='bounded',bounds=(xx[idx-1],xx[idx+1]),options={'xatol':1e-13})
      if opt.fun<x:x,y=opt.fun,opt.x
   item[['Kmin','Kmax'][side]]={'value':sign*x,'h_observed':y}
  result.append(item)
 return dict(sampled_runs=result,endpoints=[values[0],values[-1]])
def plain(v):
 if isinstance(v,(float,np.floating)):
  if not math.isfinite(v):return '+inf'if v>0 else '-inf'
  return float(v)
 if isinstance(v,dict):return {k:plain(t)for k,t in v.items()}
 if isinstance(v,(list,tuple)):return [plain(t)for t in v]
 return v
def main():
 data=json.loads(Path('panels.json').read_bytes())
 out=[];tests=0;max_delta=0;counts=Counter()
 for key,raw in data.items():
  if key in ['C1','C2','C3']:continue
  for style in styles:
   if style!='free' and parse(raw['rows'][0][0])>0:continue
   n=1024 if (key,style)in focus else N
   v={'key':key,'style':style,'subdivisions':n}
   for mode in ['rank','file','all']:
    model=Profile(raw,mode,style)
    v[mode]=runs(model.interval,n)
    if (key,style)in focus:
     checks=[]
     for h in np.linspace(1.,2.,17):
      answer=model.lp(h)
      expect=model.interval(h)
      assert bool(answer)==bool(expect),(key,style,mode,h,answer,expect)
      if answer:
       for a,b in zip(answer,expect):
        if math.isinf(a)or math.isinf(b):assert a==b;continue
        error=abs(a-b)/max(1.,abs(b));max_delta=max(error,max_delta)
        assert error<1e-5,(key,style,mode,h,answer,expect,error)
      checks.append(answer)
      tests+=1
     v[mode]['LP_at_1_plus_k_over_16']=checks
   code=''.join('1'if v[q]['sampled_runs']else'0'for q in ['rank','file','all'])
   counts[style+' '+code]+=1
   if (key,style)in focus:
    print(key,style,code,flush=True)
    for m in ['rank','file','all']:print(m,plain(v[m]['sampled_runs']))
   out.append(v)
 assert len(out)==117
 print('cases',len(out),'checks',tests,'max delta',max_delta,counts)
 obj={'description':'Numerical interval projection at grid h in [1,2] and local refinement; grid is not an exclusion proof. Kmin/Kmax are observed limiting candidates, not necessarily attained. +inf indicates sampled absence of a finite upper bound. An empty run means no grid witness. Per-mode checks at h=1+k/16 use a second LP on the seven selected cases.','LP_checks':tests,'LP_max_error_scaled':max_delta,'observed':dict(counts),'profiles':out}
 Path('alt_profile.json').write_bytes((json.dumps(plain(obj),indent=1,allow_nan=False)+'\n').encode())
if __name__=='__main__':main()
