"""Secondary bounds after looking at [1,2]. Seed from a wider numerical scan."""
from seeds import prepare,gain,minimize,np
from globalfit import *
def wider(k,b):
 R=data()[k];x,m,G=prepare(R)
 if b=='common':G*=0
 L=np.log(x[0]/x[-1]);S=3*((m-m.mean())**2).sum()+np.trace(G)
 def loss(z):return -gain(x,m,G,*z)/S
 grid=[(loss((p,h)),p,h)for p in np.linspace(L-3,3,21)for h in [.5,1.,1.5,2.,2.5,3.,3.5,4.]]
 seeds=[]
 for _,p,h in sorted(grid)[:7]:
  ans=minimize(loss,(p,h),bounds=[(L-20,20),(.5,4.)],method='L-BFGS-B',options=dict(ftol=1e-15,gtol=1e-10))
  seeds.append((ans.fun,*ans.x))
 _,p,h=min(seeds)
 model=make(R,b);w=solve(model,[float(p),float(h)],tol=.0001,maxnodes=95000,margin=(F(1,2),F(4)))
 model.grid.cache_clear()
 print(k,b,w,flush=True)
 return w
if __name__=='__main__':dump('wide',{k+' '+str(b):wider(k,b)for k in ['X8','X7']for b in ['raw','common',12]})
