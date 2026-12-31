"""Optional search for normalized feasibility witnesses. Not used in verification."""
import numpy as np
from scipy.optimize import least_squares
from core import *
def sample(row,sd,seed,trials=5):
 rng=np.random.default_rng(seed);n=int(row['n'])
 m,d=np.array([list(map(float,parse(row[f])))for f in 'XYZuvw']).T
 scale=np.array([m[0],m[0]*m[2],m[2]]*2)
 goal=m/scale;g=d/scale;fac=(n-1)*(1 if sd else n)
 def f(q):
    x,z=q[:n],q[n:];b=np.stack([x,x*z,z]);mu=b.mean(axis=1)
    return (np.r_[mu,np.sqrt(np.sum((b-mu[:,None])**2,axis=1)/fac)]-goal)/g
 best=1e8;ans=None
 for j in range(trials):
    def vec(u):
        x=rng.normal(size=n);x-=x.mean()
        return np.maximum(.001,1+x*u*np.sqrt(fac)/np.linalg.norm(x))
    q=np.concatenate([vec(goal[i])for i in (3,5)])
    for limit in (0,.49,.49997,.99997):
        def ff(z):
            y=f(z);return y-np.clip(y,-limit,limit)
        q=least_squares(ff,q,bounds=(1e-12,10),max_nfev=100,ftol=1e-10,xtol=1e-10,gtol=1e-10).x
        r=max(abs(f(q)))
        if r<best:best=r;ans=q.copy()
        if best<=.49999:break
    if best<=.49999:break
 return best,ans
def main():
 out=[]
 for sd in [0,1]:
    for row in inp('source/reported'):
        n=int(row['n']);i=int(row['row'])
        if realtest(box(row,F(1)),n,sd)!='open':continue
        v,x=sample(row,sd,5567+100*sd+i,4 if n>2 else 2)
        print(i,sd,round(float(v),6),flush=True)
        if v<1:out.append([i,sd,' '.join(format(q,'.14g')for q in x)])
 put('witness','row sd normalized',out)
if __name__=='__main__':main()
