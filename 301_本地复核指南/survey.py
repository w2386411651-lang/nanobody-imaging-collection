"""Exploratory one-row transpositions. Global proofs are built separately."""
from reader import *
import sys
sys.path.insert(0,'../../.research-deps')
import numpy as np
from scipy.optimize import minimize_scalar
def parse(p):
 v=[(F(x),j,list(map(F,y)))for x,j,y in p['rows']if F(x)>0]
 return np.array([float(x)for x,_,_ in v]),[j for _,j,_ in v],np.array([[float(v)for v in y]for _,_,y in v])
def scan(p,h):
 x,ids,y=parse(p);n,m=y.shape
 scale=float(np.ptp(y))
 offset=y.mean();mu=(y.mean(axis=1)-offset)/scale
 D=(y-y.mean(axis=1,keepdims=True))/scale
 versions=[D];swaps=[None]
 for i,r in enumerate(ids):
  for l,j in combinations(range(m),2):
   w=D.copy();w[i,[l,j]]=w[i,[j,l]]
   versions.append(w);swaps.append((r,l+1,j+1))
 V=np.array(versions)
 z=x**h;grid=np.linspace(-12,12+np.log(z[-1]/z[0]),481)
 def shape(t):
  f=z/(z+t);u=t/(z+t)
  c=np.where(t>z[0],f-f.mean(axis=-1,keepdims=True),-u+u.mean(axis=-1,keepdims=True))
  return f,c
 t=z[0]*np.exp(grid[:,None]);f,c=shape(t)
 scores=m*((c@mu)**2/np.sum(c*c,axis=1))[:,None]+np.sum(np.einsum('ij,ajk->iak',f,V)**2,axis=2)/np.sum(f*f,axis=1)[:,None]
 out=[]
 for k,W in enumerate(V):
  def gain(u):
   t=z[0]*math.exp(u);f,c=shape(t)
   return m*(c@mu)**2/(c@c)+np.linalg.norm(f@W)**2/(f@f)
  s=scores[:,k]
  pts=[(s[0],None),(s[-1],None)]
  for j in np.where((s[1:-1]>=s[:-2])&(s[1:-1]>s[2:]))[0]+1:
   if s[j]<s.max()-1e-2:continue
   item=minimize_scalar(lambda u:-gain(u),bounds=grid[[j-1,j+1]],method='bounded',options={'xatol':1e-12})
   pts.append((-item.fun,item.x))
  score,where=max(pts,key=lambda w:w[0])
  rec=None
  if where is not None:
   T=z[0]*math.exp(where);K=T**(1/h);f,c=shape(T)
   a=(c@mu)/(c@c);b=offset-scale*f.mean()*a
   amps=scale*(a+(f@W)/(f@f))
   if x[0]<K<x[-1]and min(amps)>0:
    rec=dict(K=float(K),base=float(b),amin=float(min(amps)),rss=float(scale**2*(m*(mu@mu)+(W*W).sum()-score)))
  out.append((swaps[k],rec))
 return out
def run(P):
 result=[];rows=[]
 for k,p in P.items():
  if k.startswith('C'):continue
  for h in [1,2]:
   v=scan(p,h);raw=v[0][1];q=[(max(y['K']/raw['K'],raw['K']/y['K']),j,y)for j,y in v[1:]if raw and y]
   if q:best,swap,moved=max(q)
   else:best=swap=moved=None
   result.append(dict(key=k,kind=p['kind'],h=h,raw=raw,best=best,swap=swap,altered=moved,eligible=len(q),attempted=len(v)-1))
   rows.append([k,p['kind'],h,len(v)-1,len(q),raw['K']if raw else '',*(swap or ['']*3),moved['K']if moved else '',best or ''])
 dump('survey',result)
 write('survey','key type h swaps eligible Kfile row col1 col2 Kother fold',rows)
 for h in [1,2]:
  a=sorted([d for d in result if d['h']==h and d['best']],key=lambda d:-d['best'])
  print('h',h,'entries',len(a),sum(d['eligible']for d in a))
  for d in a[:11]:print(d['key'],d['swap'],*[round(x,6)for x in (d['best'],d['raw']['K'],d['altered']['K'],d['raw']['base'],d['altered']['base'])])
if __name__=='__main__':run(get('panels'))
