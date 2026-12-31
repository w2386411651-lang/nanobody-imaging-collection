"""Interval feasibility of a common decreasing profile. Units here are display pixels."""
import csv,json,math,itertools
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from itertools import product,combinations
from math import inf
axes=json.loads(Path('source/axes.json').read_bytes())
with open('source/bands.csv',encoding='utf8')as f:
 raw={(v['panel'],v['time'],int(v['rank']),int(v['cut']),int(v['seconds'])):(int(v['top']),int(v['bottom']))for v in csv.DictReader(f)}
ts=[150,200,300,400,500,600,700];ks=list(range(1,8));labels=list(axes)
def get(panels,times=ts,keys=ks,cut=32,sec=3,transpose=False):
 v={}
 for n in panels:
  z=axes[n]['y0']
  for i in (times if transpose else keys):
   row=[]
   for j in (keys if transpose else times):
    t,k=(i,j)if transpose else(j,i)
    a,b=raw[n,str(t),k,cut,sec]
    row.append((z-b,z-a))
   v[n+'.'+str(i)]=row
 return v
def bounds(table,e):
 a=np.array(list(table.values()),dtype=float)
 return np.maximum(a[:,:,0]-e,0),a[:,:,1]+e
def solve(table,e=2.5,offset=True):
 lo,hi=bounds(table,e)
 m,n=lo.shape
 # A flat track may be represented by zero amplitude. Keep it out of the inverse transform.
 mask=(lo.max(1)>hi.min(1)+1e-12)if offset else (lo.max(1)>1e-12)
 rows=np.where(mask)[0];r=len(rows);ii,jj=np.indices((r,n))
 h=2*r if offset else r
 a=np.zeros((r*n,n+h));a[np.arange(r*n),jj.ravel()]=1
 if offset:a[np.arange(r*n),n+r+ii.ravel()]=-1
 b=-a.copy()
 a[np.arange(r*n),n+ii.ravel()]=-hi[rows,:].ravel()
 b[np.arange(r*n),n+ii.ravel()]=lo[rows,:].ravel()
 g=np.zeros((n-1,n+h))
 for j in range(n-1):g[j,j+1]=1;g[j,j]=-1
 A=np.vstack((a,b,g))
 bb=[(1,1)]+[(0,1)]*(n-1)
 if offset:bb[n-1]=(0,0)
 bb+=[(0,None)]*r
 if offset:bb+=[(None,None)]*r
 opt=linprog(np.zeros(n+h),A_ub=A,b_ub=np.zeros(len(A)),bounds=bb,method='highs',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
 if not opt.success:
  if opt.status not in (2,4):raise RuntimeError(opt.message)
  return None
 x=opt.x
 assert max(A@x)<1e-7 and min(-np.diff(x[:n]))>=-1e-8
 f=x[:n];amps={}
 for l,k in enumerate(table):
  if mask[l]:
   i=int(np.searchsorted(rows,l))
   amp=1/x[n+i];c=-amp*x[n+r+i] if offset else 0
  else:amp=0;c=lo[l].max() if offset else 0.
  pred=c+amp*f
  assert np.all(lo[l]<=pred+1e-5)and np.all(pred<=hi[l]+1e-5)
  amps[k]=[float(c),float(amp)]
 return dict(profile=f.tolist(),parameters=amps)
def span(table,e=2.5):
 lo,hi=bounds(table,e)
 w=list(table);m,n=lo.shape
 best=(0,None)
 for i,j in combinations(range(n),2):
  if min(lo[:,i])<=0:continue
  u=lo[:,j]/hi[:,i];v=hi[:,j]/lo[:,i]
  r=u.argmax();s=v.argmin()
  gap=u[r]-v[s]
  if gap>best[0]:best=(float(gap),[w[r],w[s],i,j,float(u[r]),float(v[s])])
 return best
def threshold(table,offset=True,steps=23):
 low=0;high=2.5
 while solve(table,high,offset) is None:high*=2
 for _ in range(steps):
  mid=(low+high)/2
  if solve(table,mid,offset) is not None:high=mid
  else:low=mid
 return high
