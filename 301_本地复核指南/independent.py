"""Independent numerical least squares using the full data matrix."""
import sys
sys.path.insert(0,'../../.research-deps')
import numpy as np
from reader import *
from verify import raw
from itertools import product,permutations
def solve(x,y,K,h,common):
 n,m=y.shape
 g=1/(1+(K/x)**h)
 B=np.repeat(g,m)[:,None]if common else np.kron(g[:,None],np.eye(m))
 Z=np.column_stack([np.ones(n*m),B])
 co=np.linalg.lstsq(Z,y.ravel(),rcond=None)[0]
 err=Z@co-y.ravel()
 return float(err@err),co
def data(p):
 R=raw(p);a=np.array(R,float)
 return a[:,0],a[:,1:]
def verify():
 stats=[];P={**get('panels'),**get('external')}
 for pre in ['','external_']:
  worst=[0.,0.];count=0;test=0
  for item in get(pre+'matrices'):
   x,y=data(P[item['group']]);n,m=y.shape;h=item['h'];i=item['index']
   k=math.sqrt(x[i]*x[i+1]/2)
   def compare(Y,common):
    return (solve(x,Y,2*k,h,common)[0]-solve(x,Y,k,h,common)[0])/np.ptp(y)**2
   for j,field in enumerate(['file','M']):
    delta=compare(y,bool(j));v=item[field]/1e14
    assert delta*v>0
    worst[j]=max(worst[j],abs(delta-v));count+=1
   if item['code']=='both':
    for v,s in item['witness']:
     z=np.zeros(m);z[:2]=[1,-1];z/=np.sqrt(2)
     Y=y.mean(axis=1,keepdims=True)+np.outer(np.linalg.norm(y-y.mean(axis=1,keepdims=True),axis=1)*s,z)
     assert np.max(abs(Y.mean(axis=1)-y.mean(axis=1)))<1e-8
     assert np.max(abs(Y.var(axis=1)-y.var(axis=1)))<1e-7
     delta=compare(Y,False);assert delta*v>0 and abs(delta-v/1e14)<1e-8
     if item['positive']:
      for K in [k,2*k]:assert min(solve(x,Y,K,h,False)[1][1:])>0
     test+=1
  assert max(worst)<1e-7
  stats.append(dict(source=pre or'development',checks=count,max_error=worst,witnesses=test))
 for case in get('examples'):
  p=P[case['group']];x,y=data(p);j,l,r=case['swap'];i=[row[1]for row in p['rows']if F(row[0])>0].index(j)
  for v in ['file','common','moved']:
   if v=='moved':y[i,[l-1,r-1]]=y[i,[r-1,l-1]]
   w=case[v];rss,co=solve(x,y,w['K'],case['h'],v=='common')
   assert abs(rss-w['rss_at_mid'])<1e-9*np.ptp(y)**2 and min(co[1:])>0
 # Numerical optimization of all 7776 assignments from the original observations
 x,y=data(P['X8']);orders=np.array(list(permutations(range(3))));indices=np.array([[0,*v]for v in product(range(6),repeat=5)])
 allY=np.take_along_axis(y[None,:,:],orders[indices],axis=2)
 mu=y.mean(axis=1);E=allY-mu[None,:,None]
 for h in [1,2]:
  def score(K):
   g=1/(1+(K[:,None]/x)**h);c=g-g.mean(axis=1,keepdims=True)
   return 3*((c*mu).sum(axis=1))**2/(c*c).sum(axis=1)+((g[:,:,None]*E).sum(axis=1)**2).sum(axis=1)/(g*g).sum(axis=1)
  l=np.full(len(E),x[0]);r=np.full(len(E),x[-1])
  for i in range(65):
   a,b=(2*l+r)/3,(l+2*r)/3
   up=score(a)<score(b)
   l=np.where(up,a,l);r=np.where(up,r,b)
  k=(l+r)/2
  rng=get('bounds')[str(h)]['all_permutations']
  for estimate,it in zip([min(k),max(k)],rng):assert abs(estimate-float(F(it['lo'])))<.03
  stats.append(dict(h=h,perms=len(E),minimum=min(k),maximum=max(k)))
 print(stats);dump('independent',stats)
if __name__=='__main__':verify()
