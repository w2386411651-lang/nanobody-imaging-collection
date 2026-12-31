"""Low-dimensional calibration tests on previously reported interval pairs."""
from model import *
import numpy as np
from scipy.optimize import linprog
models={'constant':0,'linear':1,'hinge':2,'separate_time':3,'by_rank':4,'two_by_rank':5}
held=[80,110,125,150,300,500,700]
def design(i,t,k,mode,ts):
 g=models[mode];basis=[int(i==2),int(i==3)]
 rank=[int(k==a)for a in range(1,8)]
 x=(t-120)/100
 extra=[[],[x],[min(0,x),max(0,x)],[int(t==u)for u in ts[1:]],
        [r*x for r in rank],[r*v for r in rank for v in [min(0,x),max(0,x)]]][g]
 return basis+rank+extra
def lp(mode,ts=times,hold=False,e=2.5):
 rows=stack(ts,e=e)
 x=np.array([design(*r[2],mode,ts)for r in rows],float)
 train=np.array([not hold or r[2][1]not in held for r in rows])
 rank=np.linalg.matrix_rank(x[train])
 b=np.array([ratio(v) for v in rows])
 with np.errstate(divide='ignore'):bounds=np.log(b)
 target=np.r_[np.zeros(x.shape[1]),1.]
 u=np.vstack([np.c_[x[train],-2*np.ones(sum(train))],np.c_[-x[train],-2*np.ones(sum(train))]])
 d=np.r_[bounds[train,1],-bounds[train,0]]
 keep=np.isfinite(d);u=u[keep];d=d[keep]
 opt=linprog(target,A_ub=u,b_ub=d,bounds=[(None,None)]*(len(target)-1)+[(0,None)],method='highs')
 assert opt.success,opt.message
 # Dual certificate independent of primal fit
 dual=opt.ineqlin.marginals
 assert max(dual)<=1e-8 and max(abs((u.T@dual-target)[:-1]))<1e-8 and (u.T@dual-target)[-1]<=1e-8
 assert abs(dual@d-opt.fun)<1e-8
 pred=x@opt.x[:-1]
 miss=np.maximum(0,np.maximum(pred-bounds[:,1],bounds[:,0]-pred))/2
 assert max(miss[train])<=opt.fun+1e-8
 answer=dict(parameters=len(opt.x)-1,rank=int(rank),training=int(train.sum()),s=exp(opt.fun),dual=exp(dual@d),coeff=opt.x[:-1].tolist())
 if hold:
  target=test=~train;ix=int(np.argmax(miss*test))
  answer.update(test=int(sum(test)),test_s=exp(max(miss[test])),worst=rows[ix][-1],count_ok=int(sum(miss[test]<=1e-8)),count_105=int(sum(miss[test]<=log(1.05)+1e-8)),count_110=int(sum(miss[test]<=log(1.10)+1e-8)))
 return answer
def compute():
 return {k:{mode:lp(mode,ts,hold)for mode in models if not (hold and mode=='separate_time') and not (k=='after'and 'hinge'==mode or k=='after'and mode=='two_by_rank')}for k,ts,hold in [('full',times,False),('held',times,True),('after',[t for t in times if t>=130],False)]}
def poly(hold=False,e=2.5,cut=32,sec=3,drop=None):
 rows=stack(times,e=e,cut=cut,sec=sec)
 z=np.array([design(*v[2],'hinge',times)for v in rows])
 mask=np.array([(not hold or v[2][1]not in held)and v[2][2]!=drop for v in rows])
 with np.errstate(divide='ignore'):y=np.log([ratio(v)for v in rows])
 def system(mask):
  u=np.r_[z[mask],-z[mask]];d=np.r_[y[mask,1],-y[mask,0]]
  ok=np.isfinite(d)
  return u[ok],d[ok]
 u,d=system(mask)
 def fit(c):
  r=linprog(c,A_ub=u,b_ub=d,bounds=(None,None),method='highs')
  if not r.success:return
  assert max(u@r.x-d)<1e-7 and abs(r.fun-d@r.ineqlin.marginals)<1e-7
  return r.fun
 if fit(np.zeros(11))is None:return dict(fits=False)
 def support(c):return [fit(c),-fit(-c)]
 bounds=[np.exp(support(c)).tolist()for c in np.eye(11)[:2]]
 info=dict(fits=True,range=bounds)
 if hold and not drop:
  miss=[]
  for c,(a,b),r in zip(z[~mask],y[~mask],[r for r,yes in zip(rows,mask)if not yes]):
   l,h=support(c)
   miss.append([*r[2],exp(l),exp(h),exp(max(0,h-b,a-l)/2)])
  info.update(max_s=max(row[5]for row in miss),ok=sum(row[5]<=1+1e-8 for row in miss),ok105=sum(row[5]<=1.05+1e-8 for row in miss),both=miss)
 return info
def extended():
 ans=compute()
 ans['extra']=dict(hold=poly(True),main=poly(),drop=[poly(drop=k)for k in range(1,8)],widths={str(e):[lp('hinge',e=e)['s'],poly(e=e)] for e in (1.5,2.5,4.5,6.5)},digitize=[poly(cut=c,sec=s)for c,s in [(24,3),(40,3),(32,5)]])
 return ans
if __name__=='__main__':
 Path('compact.json').write_bytes((json.dumps(extended(),indent=2)+'\n').encode())
